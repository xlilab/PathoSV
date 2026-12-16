"""Patient-context review routing. Evidence labels here are not variant classifications."""
import bisect
from . import syndrome, evidence_kb, kb_candidates, recurrence
import csv
import hashlib
import math
import gzip
import json
import re
from collections import Counter, defaultdict
from html import escape

from .sv_results import read_rows, write_tsv

REPORT = "PathoSV_clinical_review.html"
TABLE = "clinical_sv_review.tsv"
LABELS = {"C1a": "重点复核·已有可信变异证据", "C1b": "重点复核·机制支持的新候选",
          "C2": "疾病相关待验证", "C3": "研究或携带线索", "C4": "技术冲突"}
PRIMARY_TIERS = ("C1a", "C1b", "C2")
HIGH_AF_REVIEW = 0.01
LARGE_CNV = 10_000_000
DEPTH_CNV = 100_000
FUNCTIONAL_TDR = 0.25
PHASE_LABELS = {"in_trans": "反式（已提供证据）", "in_cis": "顺式（已提供证据）",
                "unknown": "相位未确定", "not_assessed": "第二等位基因和相位未系统评估"}
FIELDS = (
    "tier", "sv_id", "caller_id", "chromosome", "start_1based", "end_1based", "sv_type", "gt",
    "genes", "patient_relevance", "mechanism", "inheritance", "technical_tier", "technical_flags",
    "depth_evidence", "normalized_depth_ratio", "population_af", "max_tdr", "matched_hpo", "clinvar_snapshot",
    "clinvar_hints", "reviewed_sources", "selection", "reason", "verification",
    "disease_genes", "disease_gene_evidence", "review_flags", "population_af_status",
    "population_match_count", "breakpoint_context", "mechanism_fit", "phase", "phase_source", "disease_gene_sources",
) + recurrence.FIELDS
INHERITANCE = {"AD", "AR", "XL", "unknown"}
MECHANISM = {"HI", "TS", "biallelic_LoF", "GOF", "DN", "splice", "other", "unknown"}
CLINVAR_TYPES = {"Deletion": "DEL", "copy_number_loss": "DEL", "Duplication": "DUP",
                 "copy_number_gain": "DUP", "Inversion": "INV", "Insertion": "INS"}
PATHOGENIC = {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"}


def term(value):
    return value.strip().casefold()


def text_list(value, label):
    if not isinstance(value, list) or any(not isinstance(item, str) or not item.strip() for item in value):
        raise ValueError(f"{label} must be a list of nonempty strings.")
    return [item.strip() for item in value]


def objects(value, label):
    if not isinstance(value, list) or any(not isinstance(item, dict) for item in value):
        raise ValueError(f"{label} must be an array of objects.")
    return value


def empty_context():
    return {"disease": "", "hpo": [], "excluded_hpo": [], "inheritance": "unknown", "sample_qc": "not_assessed",
            "panel": [], "reviewed_variants": [], "allelic_evidence": [], "version": ""}


def read_case(path, knowledge=None):
    context = empty_context()
    supplied = {"assembly": "GRCh38"}
    if path is not None:
        with path.open(encoding="utf-8") as handle:
            supplied = json.load(handle)
    if not isinstance(supplied, dict) or supplied.get("assembly") != "GRCh38":
        raise ValueError("Clinical context must be a JSON object with assembly GRCh38.")
    validate_case(supplied, context)
    if knowledge is not None:
        data = knowledge.read_bytes()
        package = json.loads(gzip.decompress(data) if knowledge.suffix == ".gz" else data)
        if (not isinstance(package, dict) or package.get("assembly") != "GRCh38"
                or any(not isinstance(package.get(key), str) or not package[key].strip()
                       for key in ("version", "source", "license"))
                or set(package) - {"assembly", "version", "source", "license", "groups", "panel", "reviewed_variants"}):
            raise ValueError("Clinical knowledge requires GRCh38, version, source, license and curated records.")
        package_context = empty_context()
        validate_case({key: value for key, value in package.items() if key not in {"source", "license", "groups"}},
                      package_context)
        groups = package.get("groups", {})
        if not isinstance(groups, dict):
            raise ValueError("Invalid MONDO group index.")
        context["_group_query"] = term(context["disease"])
        context["_descendants"] = set(text_list(groups.get(term(context["disease"]), []), "descendants"))
        selected = [entry for entry in package_context["panel"]
                    if context_relevance(context, entry) != "panel_overlap"]
        if context["_descendants"]:
            signals,extra=syndrome.index(package_context["panel"],context["_descendants"],context)
            direct={e["gene"].upper() for e in selected+context["panel"]
                    if context_relevance(context,e) in ("disease_match","disease_group") or len(set(e["hpo"]) & set(context["hpo"]))>=2}
            context["_signals"]=signals
            context["_extra"]={g:v for g,v in extra.items() if g not in direct}
        # Keep a separate index for exploration, outside patient evidence.
        context["_reverse_panel"] = package_context["panel"]
        context["_reverse_groups"] = groups
        context["panel"] += selected
        context["reviewed_variants"] += package_context["reviewed_variants"]
        context["knowledge"] = {key: package[key] for key in ("version", "source", "license")}
        context["knowledge"]["sha256"] = hashlib.sha256(data).hexdigest()
        context["knowledge"]["matched_panel_entries"] = len(selected)
    return context


def validate_case(supplied, context):
    unexpected = supplied.keys() - context.keys() - {"assembly"}
    if unexpected:
        raise ValueError(f"Unrecognized clinical context fields: {', '.join(sorted(unexpected))}.")
    context.update(supplied)
    for key in ("disease", "version", "inheritance", "sample_qc"):
        if not isinstance(context[key], str):
            raise ValueError(f"Clinical context {key} must be a string.")
        context[key] = context[key].strip()
    context["hpo"] = text_list(context["hpo"], "hpo")
    context["excluded_hpo"] = text_list(context["excluded_hpo"], "excluded_hpo")
    if set(context["hpo"]) & set(context["excluded_hpo"]):
        raise ValueError("A phenotype cannot be both observed and excluded.")
    if any(not re.fullmatch(r"HP:[0-9]{7}", item) for item in context["hpo"] + context["excluded_hpo"]):
        raise ValueError("Use HPO identifiers of the form HP:0000000.")
    if context["inheritance"] not in INHERITANCE or context["sample_qc"] not in {"pass", "fail", "not_assessed"}:
        raise ValueError("Invalid clinical inheritance or sample QC status.")
    for row in objects(context["panel"], "panel"):
        required = ("gene", "disease", "source", "mechanism", "inheritance")
        if any(not isinstance(row.get(key), str) or not row[key].strip() for key in required):
            raise ValueError("Each panel entry requires gene, disease, source, mechanism and inheritance.")
        if row["mechanism"] not in MECHANISM or row["inheritance"] not in INHERITANCE:
            raise ValueError("Invalid panel mechanism or inheritance.")
        for key in required:
            row[key] = row[key].strip()
        row["hpo"] = text_list(row.get("hpo", []), "panel.hpo")
        row["disease_aliases"] = text_list(row.get("disease_aliases", []), "panel.disease_aliases")
        if row.get("gene_disease_evidence", "unspecified") not in {"definitive", "strong", "moderate", "unspecified"}:
            raise ValueError("Invalid gene_disease_evidence in clinical panel.")
        if any(not re.fullmatch(r"HP:[0-9]{7}", item) for item in row["hpo"]):
            raise ValueError("Use HPO identifiers of the form HP:0000000 in the panel.")
    for row in objects(context["reviewed_variants"], "reviewed_variants"):
        required = ("chromosome", "sv_type", "gene", "disease", "source", "review")
        if any(not isinstance(row.get(key), str) or not row[key].strip() for key in required):
            raise ValueError("Reviewed variants require chromosome, sv_type, gene, disease, source and review.")
        start, end = row.get("start_1based"), row.get("end_1based")
        if (type(start) is not int or type(end) is not int or not 1 <= start < end
                or not re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2]|X|Y)", row["chromosome"])
                or row["sv_type"] not in {"DEL", "DUP", "INV", "INS"}
                or row["review"] not in {"expert_panel", "laboratory_confirmed"}):
            raise ValueError("Invalid reviewed-variant coordinates, type or review provenance.")
    seen = set()
    for row in objects(context["allelic_evidence"], "allelic_evidence"):
        required = ("caller_id", "gene", "disease", "phase", "source", "second_allele_id", "second_allele_review")
        if any(not isinstance(row.get(key), str) or not row[key].strip() for key in required):
            raise ValueError("Allelic evidence requires caller ID, gene, disease, phase, source and second-allele ID and review.")
        key = row["caller_id"], row["gene"].upper(), term(row["disease"])
        if (row["phase"] not in {"in_trans", "in_cis", "unknown"} or key in seen
                or row["second_allele_review"] not in {"P_LP", "candidate"}):
            raise ValueError("Invalid or duplicate allelic evidence for this call, gene and disease.")
        seen.add(key)
    if (context["panel"] or context["reviewed_variants"] or context["allelic_evidence"]) and not context["version"]:
        raise ValueError("Supply a version for a clinical panel or reviewed-variant source.")


def rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


class Intervals:
    def __init__(self, records):
        groups = defaultdict(list)
        for group, start, end, value in records:
            groups[group].append((start, end, value))
        self.groups = {}
        for group, values in groups.items():
            values.sort(key=lambda row: row[:2])
            max_end = 0
            ends = []
            for _, end, _ in values:
                max_end = max(max_end, end)
                ends.append(max_end)
            self.groups[group] = ([row[0] for row in values], ends, values)

    def query(self, group, start, end):
        if group in self.groups:
            starts, max_ends, values = self.groups[group]
            for left, right, value in values[bisect.bisect_left(max_ends, start):bisect.bisect_right(starts, end)]:
                if right >= start:
                    yield left, right, value


def context_relevance(context, entry):
    names = [entry["disease"], *entry.get("disease_aliases", ())]
    if context["disease"]:
        if term(context["disease"]) in {term(name) for name in names}:
            return "disease_match"
        if term(context["disease"]) == context.get("_group_query") and context["_descendants"].intersection(entry.get("disease_aliases", ())):
            return "disease_group"
        return "hpo_secondary" if set(context["hpo"]) & set(entry["hpo"]) else "panel_overlap"
    return "hpo_match" if set(context["hpo"]) & set(entry["hpo"]) else "panel_overlap"


def group_context(context):
    panel = defaultdict(list)
    for entry in context["panel"]:
        panel[entry["gene"].upper()].append((entry, context_relevance(context, entry)))
    reviewed = defaultdict(list)
    for entry in context["reviewed_variants"]:
        reviewed[(entry["chromosome"], entry["start_1based"], entry["end_1based"],
                  entry["sv_type"])].append(entry)
    return panel, reviewed


def eligible_key(row):
    return row["CHROM"], int(row["START"]), int(row["END"]), row["SVTYPE"], row["Call_ID"]


def technical_key(row):
    start = int(row["pos_1based"])
    kind = row["sv_type"]
    end = start + int(row["sv_length_bp"]) if kind == "INS" and row["sv_length_bp"] else (
        int(row["end_1based"]) if row["end_1based"] else start)
    return row["chromosome"], start, end, kind, row["caller_id"]


def discover(output, eligible, technical, refs, context):
    """Find protected events before the population AF and tissue TDR branches."""
    panel, reviewed = group_context(context)
    context["_gene_ref"]=refs["gene"]
    genes = Intervals((row["CHROM"], int(row["START"]), int(row["END"]),
                       (row["SYMBOL"].upper(), int(row["START"]), int(row["END"])))
                      for row in rows(refs["gene"]) if row["SYMBOL"].upper() in panel)
    extra=context.get("_extra",{})
    targets=Intervals((r["CHROM"],int(r["START"]),int(r["END"]),r["SYMBOL"].upper())
                      for r in rows(refs["gene"]) if r["SYMBOL"].upper() in extra) if extra else None
    pairs=context["_syndrome_pairs"]={}
    clinvar = Intervals(((row["CHROM"], CLINVAR_TYPES[row["SVTYPE"]]), int(row["START"]),
                         int(row["END"]), row)
                        for row in rows(refs["clinvar"])
                        if row["SVTYPE"] in CLINVAR_TYPES)
    calls = {eligible_key(row): row for row in read_rows(eligible)}
    if context.get("_kb_folder"):kb_candidates.discover(output,calls,refs,context)
    result = {}
    for record in read_rows(technical):
        if "no_called_alt_genotype" in record["technical_flags"]:
            continue
        key = technical_key(record)
        chrom, pos, end, kind, _ = key
        if end < pos or key in result:
            continue
        gene_end = pos if kind in {"INS", "BND"} else end
        if targets and "invalid_interval" not in record["technical_flags"].split(";"):
            matched={g for _,_,g in targets.query(chrom,pos,gene_end)}
            if matched:
                pairs[key]=matched
        hits = sorted({gene for _, _, gene in genes.query(chrom, pos, gene_end)})
        matches = []
        if kind in {"DEL", "DUP", "INV", "INS"} and end > pos:
            for left, right, entry in clinvar.query((chrom, kind), pos, end):
                overlap = min(end, right) - max(pos, left)
                if 10 * overlap >= 9 * max(end - pos, right - left):
                    matches.append(entry)
        positive = {row["ALLELEID"] for row in matches
                    if term(row["CLNSIG"].replace("_", " ")) in PATHOGENIC}
        verified = reviewed.get(key[:4], [])
        if "invalid_interval" in record["technical_flags"].split(";"):
            continue
        if hits or positive or verified:
            result[key] = (record, hits, positive, verified, matches)

    context["_syndrome_calls"]={k:r for k,r in calls.items() if k in pairs}
    write_tsv(output/"syndrome_protected.tsv",("CHROM","START","END","SVTYPE","Call_ID"),context["_syndrome_calls"].values())
    selection = output / "clinical_protected_eligible.tsv"
    write_tsv(selection, ("CHROM", "START", "END", "SVTYPE", "Call_ID"),
              (calls[key] for key in calls if key in result))
    return result, selection, sum(key in calls for key in result)


def mechanism_fit(kind, start, end, hit, policy, stats):
    gene, left, right = hit
    mechanism = policy["mechanism"]
    stats = stats.get(gene, {})
    tdr = stats.get("tdr")
    affected_exon = bool(stats.get("exon_hit"))
    if kind == "DEL" and mechanism in {"HI", "biallelic_LoF"}:
        if start <= left and end >= right:
            return "whole_gene_loss"
        if affected_exon:
            return "exonic_loss_needs_transcript_review"
    if kind == "DEL" and mechanism in {"other", "unknown", "splice"} and affected_exon and tdr is not None and tdr >= FUNCTIONAL_TDR:
        return "deletion_function_review"
    if kind == "DUP" and mechanism == "TS" and start <= left and end >= right:
        return "whole_gene_gain"
    if kind == "DUP" and affected_exon:
        return "duplication_topology_review"
    if kind == "INV" and start < left and end > right:
        return "intact_inversion_topology_only"
    points = (start, end) if kind == "INV" else (start,)
    if kind in {"INV", "BND", "INS"} and any(left < point < right for point in points):
        return "breakpoint_function_review"
    return "unresolved"


def assess_relevance(context, possible, verified, positive):
    disease = term(context["disease"])
    exact = [entry for entry in verified if disease and term(entry["disease"]) == disease]
    relevant = [(hit, policy) for hit, policy, relevance in possible if relevance != "panel_overlap"]
    relevance = ("disease_match" if exact or any(r == "disease_match" for _, _, r in possible)
                 else "disease_group" if any(r == "disease_group" for _, _, r in possible)
                 else "hpo_secondary" if disease and relevant else "hpo_match" if relevant
                 else "panel_overlap" if possible else "variant_evidence" if positive or verified else "not_established")
    return relevant, exact, relevance


def allele_phase(context, caller_id, policy):
    for row in context.get("allelic_evidence", ()):
        if (row["caller_id"] == caller_id and row["gene"].upper() == policy["gene"].upper()
                and term(row["disease"]) == term(policy["disease"])):
            detail = f'{row["source"]} / {row["second_allele_id"]} / {row["second_allele_review"]}'
            return row["phase"], detail, row["second_allele_review"] == "P_LP"
    return "not_assessed", "", False


def classify(key, record, hits, positive, verified, matches, context, panel,
             af=None, gene_stats=None, af_status="not_assessed"):
    chrom, pos, end, kind, caller_id = key
    if af_status == "matched" and (af is None or not 0 <= af <= 1):
        af_status = "not_assessed"
    possible = [(hit, policy, relevance) for hit in hits for policy, relevance in panel[hit[0]]]
    relevant, exact, relevance = assess_relevance(context, possible, verified, positive)
    exact_genes = {entry["gene"].upper() for entry in exact}
    genotype = record.get("gt", "").replace("|", "/")
    heterozygous = genotype in {"0/1", "1/0"}
    size = end - pos
    depth = record.get("depth_evidence")
    flags = set(record.get("technical_flags", "").split(";"))
    conflict = (depth == "discordant"
                or bool(flags & {"opposing_cnv", "opposing_cnv_boundary", "depth_sources_conflict"})
                or (bool(positive) and any(term(item["CLNSIG"].replace("_", " ")) not in PATHOGENIC
                                          and item["CLNSIG"] not in {"-", ""} for item in matches)))
    af_conflict = af is not None and af >= HIGH_AF_REVIEW
    mask = record.get("breakpoint_context", "not_assessed")
    high = (context["sample_qc"] == "pass" and record.get("technical_tier") == "high_confidence"
            and not conflict and not af_conflict and chrom not in {"chrX", "chrY"}
            and mask == "clear" and size < LARGE_CNV)
    evaluated = [(hit, policy, mechanism_fit(kind, pos, end, hit, policy, gene_stats or {}),
                  *allele_phase(context, caller_id, policy))
                 for hit, policy in relevant
                 if (context_relevance(context, policy) not in {"hpo_secondary","hpo_match"}
                     or len(set(context["hpo"]) & set(policy["hpo"])) >= 2)
                 if context["inheritance"] in {"unknown", policy["inheritance"]} or policy["inheritance"] == "unknown"]
    dosage_fits = {"whole_gene_loss", "whole_gene_gain"}
    supported = [
        entry for entry in evaluated
        if entry[2] not in {"unresolved", "intact_inversion_topology_only"} and (size < LARGE_CNV or
            (entry[2] in dosage_fits and depth == "supports" and not conflict
             and record.get("technical_tier") in {"exploratory", "high_confidence"}))
    ]
    complete_dosage = [
        (hit, policy, fit, phase, source, reviewed_second)
        for hit, policy, fit, phase, source, reviewed_second in supported
        if fit in dosage_fits and ((policy["inheritance"] == "AD" and heterozygous)
           or (policy["inheritance"] == "AR" and (genotype == "1/1" or (heterozygous and phase == "in_trans" and reviewed_second))))
    ]
    named_policies = [entry for entry in complete_dosage if context_relevance(context, entry[1]) == "disease_match"]
    known = [entry for entry in named_policies if entry[0][0] in exact_genes]
    novel = [
        entry for entry in named_policies
        if entry[1].get("gene_disease_evidence") in {"definitive", "strong"}
        and ((gene_stats or {}).get(entry[0][0], {}).get("tdr") or 0) >= FUNCTIONAL_TDR
        and (size < DEPTH_CNV or depth == "supports")
        and (entry[1]["inheritance"] != "AR" or entry[3] != "in_trans")
    ]
    ar = [entry for entry in evaluated if heterozygous and entry[1]["inheritance"] == "AR"]
    phase = "not_assessed"
    phase_sources = ""
    if ar:
        phases = {entry[3] for entry in ar} - {"not_assessed"}
        phase = next(iter(phases)) if len(phases) == 1 else "unknown" if phases else "not_assessed"
        phase_sources = "; ".join(sorted({entry[4] for entry in ar if entry[4]}))
    review_flags = []
    if conflict:
        review_flags.append("technical_or_record_conflict")
    if af_conflict:
        review_flags.append("background_af_review")
    if af_status == "not_assessed":
        review_flags.append("background_af_not_assessed")
    if ar:
        review_flags.append("ar_second_allele_" + phase)
        if phase == "not_assessed":
            review_flags.append("single_ar_allele")
    if relevant and not evaluated:
        review_flags.append("hpo_secondary_insufficient" if relevance in {"hpo_match","hpo_secondary"} else "inheritance_mismatch")
    if evaluated and not supported:
        review_flags.append("disease_gene_function_unresolved")
    if mask != "clear":
        review_flags.append("breakpoint_context_" + mask)
    if context["sample_qc"] != "pass":
        review_flags.append("laboratory_qc_" + context["sample_qc"])
    if any(fit == "intact_inversion_topology_only" for _,_,fit,*_ in evaluated):
        review_flags.append("intact_inversion_topology_only")
    if any(set(context["excluded_hpo"]) & set(policy["hpo"]) for _,policy in relevant):
        review_flags.append("excluded_phenotype_overlap")
        high = False
    if kind in {"INV","BND","INS"} and any(e[2]=="breakpoint_function_review" for e in evaluated):
        review_flags.append("intragenic_breakpoint_unconfirmed")
    core = kind=='DEL' and 200<=size<DEPTH_CNV
    locus = context.get('_loci',{}).get(key,{})
    gate = locus.get('case_evidence','not_measured')
    if high and known:
        tier, reason = "C1a", "疾病、剂量机制及等位基因证据匹配，且有精确审核变异证据"
    elif high and novel and af_status != "not_assessed" and not verified and not positive and (
            not core or (gate=='supported' and af_status=='matched' and mask=='clear')):
        tier, reason = "C1b", "疾病与全基因剂量机制匹配，具有该基因自身的功能及相应技术证据"
    elif exact or (positive and evaluated) or supported:
        tier, reason = "C2", "有患者相关的功能或变异线索，需核实机制及验证证据"
        if ar:
            reason += "；" + PHASE_LABELS[phase]
            if not any(entry[3] == "in_trans" and entry[5] for entry in ar):
                reason += "，尚缺经审核的双等位基因证据"
    elif conflict:
        tier, reason = "C4", "存在技术或变异记录冲突，患者相关证据尚不足"
    elif ar:
        tier, reason = "C3", "隐性基因单等位线索，当前功能证据不足"
    elif positive or verified:
        tier, reason = "C3", "有已知变异线索，仍需建立患者疾病与遗传方式的关联"
    else:
        tier, reason = "C3", "保留研究证据，患者相关功能尚未建立"
    if core and tier in ('C1a','C1b','C2'):
        review_flags.append('core_'+gate)
        if gate=='conflict':
            reason+='，深度或剂量模型冲突，需独立复核'
            if tier!='C1a' and not (verified or positive):
                tier='C3'
        elif gate=='difficult_region':
            reason+='，断点位于困难区域，请检查原始读段'
        elif gate!='supported':
            reason+='，联合证据未齐，见位点复核表'
        else:
            reason+='，断点、局部深度及基因型一致'
    # Context-only breakpoints are research leads if the technical or
    # functional evidence is insufficient. Preserve explicit variant evidence.
    if tier == "C2" and not exact and not positive and kind in {"INS","BND","INV"}:
        weak = []
        if af_conflict:
            weak.append("common_breakpoint")
        if flags & {"unresolved_breakend","insertion_length_unresolved","read_support_missing","invalid_interval"}:
            weak.append("unresolved_breakpoint")
        if kind=="INS" and relevance=="disease_group" and not any(
                (gene_stats or {}).get(hit[0],{}).get("exon_hit") for hit,*_ in supported):
            weak.append("group_insertion_without_exon_evidence")
        if weak:
            review_flags.extend(weak)
            tier = "C4" if conflict else "C3"
            reason = "仅有基因内断点线索，保留在附录供核查"
            if "unresolved_breakpoint" in weak:
                reason += "；断点或读段支持不完整"
            if "group_insertion_without_exon_evidence" in weak:
                reason += "；仅匹配疾病组且缺外显子重叠证据"
    if af_conflict:
        reason += "；背景频率偏高，须结合祖源、外显率与频率质量复核"
    if conflict and tier == "C2":
        reason += "；保留患者相关线索并核查证据冲突"
    verify = {
        "DEL": "核对边界、覆盖与合子状态，结合家系证据确认缺失",
        "DUP": "核对拷贝数、重复位置与方向，并确认遗传方式",
        "INV": "核对两端断点与方向，确认是否影响基因或剪接",
        "BND": "核对互配断点及方向，评估受影响基因",
        "INS": "核对插入序列、位置及受影响转录本",
    }.get(kind, "复查原始证据")
    if "intragenic_breakpoint_unconfirmed" in review_flags:
        verify += "；基因内部断点，未确认外显子或剪接损伤"
    if "intact_inversion_topology_only" in review_flags:
        verify += "；完整包围基因的倒位仅提示拓扑复核"
    if "excluded_phenotype_overlap" in review_flags:
        verify += "；核查阴性表型及发病年龄"
    if ar:
        verify += "；复查另一等位基因的 SNV、短插缺或 SV 及相位"
    display = known if tier == "C1a" else novel if tier == "C1b" else supported or evaluated
    disease_genes = {hit[0] for hit, *_ in display} | exact_genes
    mechanisms = {policy["mechanism"] for _, policy, *_ in display} - {"unknown"}
    inheritance = {policy["inheritance"] for _, policy, *_ in display} - {"unknown"}
    fits = sorted({fit for _, _, fit, *_ in display} - {"unresolved"})
    return (tier, relevance, ",".join(sorted(mechanisms)), ",".join(sorted(inheritance)), reason,
            verify, disease_genes, review_flags, ",".join(fits), phase, phase_sources)


def coverage(context):
    """Describe matching only. Gene-level callability is a separate assessment."""
    panel = context["panel"]
    public_count = context.get("knowledge", {}).get("matched_panel_entries", 0)
    supplied = len(panel) - public_count
    matches = [(i, e, context_relevance(context, e)) for i, e in enumerate(panel)]
    effective = [(i, e, mode) for i, e, mode in matches if mode != "panel_overlap"]
    genes = {e["gene"].upper() for _, e, _ in effective}
    eligible_genes = {e["gene"].upper() for _,e,mode in effective
                      if (mode in {"disease_match","disease_group"} or len(set(e["hpo"]) & set(context["hpo"]))>=2)
                      and (context["inheritance"] in {"unknown",e["inheritance"]} or e["inheritance"]=="unknown")}
    modes = Counter(mode for _, _, mode in effective)
    primary = [(i,e,m) for i,e,m in effective if m in {"disease_match","disease_group"}]
    missing = sorted(set(context["hpo"]).difference(
        hp for _, e, _ in (primary or effective) for hp in e["hpo"]))
    if not context["disease"] and not context["hpo"]:
        state = "no_context"
    elif not effective:
        state = "unmatched"
    elif modes["disease_group"] and not modes["disease_match"]:
        state = "disease_group"
    elif not modes["disease_match"]:
        state = "secondary_only" if context["disease"] else "hpo_only"
    elif missing:
        state = "partial"
    else:
        state = "disease_match"
    return {"state": state, "matched_entries": len(effective), "matched_genes": len(genes), "eligible_genes": len(eligible_genes),
            "match_modes": dict(modes), "excluded_hpo": context["excluded_hpo"],
            "excluded_overlaps": sum(bool(set(context["excluded_hpo"]) & set(e["hpo"])) for _,e,_ in effective), "unmatched_hpo": missing,
            "supplied_entries": supplied, "supplied_matches": sum(i < supplied for i, _, _ in effective),
            "knowledge_matches": public_count, "gene_callability": "not_assessed"}


SCOPE_LABEL = {
    "disease_group": "仅匹配疾病组下属条目，未确认具体亚型。",
    "no_context": "缺少疾病或 HPO，无法作患者特异判断。",
    "unmatched": "疾病或表型未匹配到面板条目，未建立患者相关基因范围。请核对疾病标识或补充面板。",
    "secondary_only": "疾病未匹配，仅有辅助 HPO 重叠，无法据此确定疾病基因范围。",
    "hpo_only": "仅匹配 HPO，未指定疾病。表型重叠仅供复核。",
    "partial": "疾病名称或标识精确匹配，部分 HPO 未匹配。",
    "disease_match": "疾病名称或标识精确匹配。"
}


def report(output, findings, context, status, snapshot, protected_count, extra=()):
    primary = [row for row in findings if row["tier"] in PRIMARY_TIERS]
    other = [row for row in findings if row["tier"] in {"C3", "C4"}]
    counts = dict.fromkeys(LABELS, 0)
    counts.update(Counter(row["tier"] for row in findings))
    case_scope = bool(context["disease"] or context["hpo"])
    priority_count = counts["C1a"] + counts["C1b"]
    scope = coverage(context)
    state = scope["state"]
    single_ar = sum("single_ar_allele" in row["review_flags"].split(",") for row in findings)
    primary_ar = sum("single_ar_allele" in row["review_flags"].split(",") for row in primary)
    scope["primary_events"]=len(primary)
    scope["appendix_events"]=len(other)
    group_stats=dict(genes_searched=len(context.get("_extra",{})),features=context.get("_signals",{}),
                     events=len({(r["sv_id"],r["caller_id"]) for r in extra}),assertions=len(extra),
                     focus_events=len({(r["sv_id"],r["caller_id"]) for r in extra if r["queue"]=="review"}),
                     genes=len({r["gene"] for r in extra}),method="group_hpo_enrichment_v2",
                     status="qc_failed" if context["sample_qc"]=="fail" else "evaluated" if context.get("_extra") and context.get("_gene_ref") else "not_applicable")
    group_stats.update(context.get("_branch_stats",{}))
    conclusion = SCOPE_LABEL[state]
    if context["sample_qc"] == "fail":
        conclusion = "样本临床质控未通过。暂缓候选结论。" + conclusion
    elif priority_count:
        conclusion += f"重点复核 {priority_count} 项，另有 {counts['C2']} 项待验证。"
    elif primary:
        conclusion += f"保留 {len(primary)} 项待验证线索。"
    elif state in {"disease_match", "partial"} and scope["eligible_genes"]:
        conclusion += "匹配范围内暂无重点或待验证候选。"
    if scope["matched_genes"] and not scope["eligible_genes"]:
        conclusion += "无条目同时满足复核所需的疾病或表型条件及遗传方式，请补充资料。"
    if scope["match_modes"].get("disease_group"):
        conclusion += f"疾病组扩展 {scope['match_modes']['disease_group']} 条，仅供复核。"
    if state in {"hpo_only","secondary_only"}:
        conclusion += "仅凭表型进入功能复核需同一条目至少两个不同阳性 HPO。"
    if scope["match_modes"].get("disease_group"):
        conclusion += "组内可能遗漏综合征，建议结合具体亚型、表型或经审核面板。"
    if scope["excluded_overlaps"]:
        conclusion += f"有 {scope['excluded_overlaps']} 条与阴性表型重叠，需复核。"
    if not primary and scope["eligible_genes"] and context["sample_qc"]!="fail" and state=="disease_group":
        conclusion += "组内暂无主表候选，仍需核查综合征及附录线索。"
    if single_ar:
        conclusion += f"隐性遗传单等位线索在主表 {primary_ar} 项、附录 {single_ar-primary_ar} 项，尚缺双等位基因证据。"
    if context["sample_qc"] == "not_assessed":
        conclusion += "尚未提供实验室样本质控结论。"
    conclusion += "未评估逐基因可检测性，不能据此排除疾病。"
    missing = ", ".join(scope["unmatched_hpo"]) or "无"
    source = context.get("knowledge", {}).get("source")

    def html(value):
        return escape(str(value)) if value not in {None, ""} else "—"

    def table(records,compact=False):
        if not records:
            return "<p>此分组暂无记录。</p>"
        return ("<table><thead><tr><th>分流</th><th>基因与变异</th><th>技术与功能证据</th>"
                "<th>疾病相关性</th><th>复核要点</th></tr></thead><tbody>" +
                "".join(
                    f"<tr><td>{html(LABELS[r['tier']])}</td><td><b>{html((r['disease_genes'] or '变异级证据') if compact else r['genes'])}</b><br>"
                    f"{html(r['sv_id'])} · GT {html(r['gt'])}</td><td>{html(r['technical_tier'])} · "
                    f"原始调用复现汇总（1KG、GTEx）{html(str(r.get('raw_1kg_n',''))+'/196，'+(str(r['raw_gtex_n'])+'/831' if r.get('raw_gtex_n','')!='' else '未评估') if r.get('raw_1kg_n','')!='' else '未评估' if recurrence.DISABLED else '不适用')}<br>"
                    f"RD {html(r['depth_evidence'])} ({html(r['normalized_depth_ratio'])}) · "
                    f"疾病基因证据 {html(r['disease_gene_evidence'])}<br>"
                    f"背景 AF {html(r['population_af'])} ({html(r['population_af_status'])})<br>"
                    f"断点环境 {html(r['breakpoint_context'])} · {html(r['technical_flags'])}</td>"
                    f"<td>{html(r['reason'])}<br>机制 {html(r['mechanism'])} · 遗传方式 {html(r['inheritance'])}"
                    f"<br>机制依据 {html(r['mechanism_fit'])} · 匹配 HPO {html(r['matched_hpo'])}"
                    f"<br>复核标记 {html(r['review_flags'])}<br>相位线索 {html(r['phase_source'])}<br>基因–疾病来源 {html(r['disease_gene_sources'])}<br>ClinVar {html(r['clinvar_hints'])} · 已审证据 {html(r['reviewed_sources'])}</td>"
                    f"<td>{html(r['verification'])}</td></tr>"
                    for r in records) + "</tbody></table>")
    supplement = ""
    if group_stats["status"]=="evaluated":
        audit=group_stats.get("audit",{})
        focus=[r for r in extra if r["queue"]=="review"]
        supplement=(f'<h2>综合征补充复核</h2><p>建议核对 {group_stats["focus_events"]} 个事件，涉及 {len(focus)} 条基因–疾病断言。'
                    f'另有 {audit.get("appendix",0)} 个事件仅列补充附录。疾病组富集表型来自数据库，未经患者病史确认。'
                    '补充检索不改变主表分级，事件可能与研究附录重叠。</p>')
        if focus:
            supplement+='<div class="scroll"><table><thead><tr><th>事件与基因</th><th>疾病与遗传方式</th><th>技术与功能</th><th>组内表型与来源</th></tr></thead><tbody>'
            for r in focus:
                ar=" · 单等位线索，需复核第二等位" if "single_ar_allele" in r["review"] else ""
                if "spectrum_hypothesis" in r["review"]:ar+=" · 扩展疾病谱假设，须核实患者表型和变异机制"
                af="无背景匹配" if r["af_status"]=="no_match" else "背景匹配且低于频率阈值"
                basis="基因内断点，损伤未确认" if r["functional_basis"]=="intragenic_breakpoint_unconfirmed" else "外显子重叠"
                mods=r["mods"] or ("该组织无参考" if status.get("mods")=="tissue_not_in_reference" else "未评估")
                tdr=f'{r["tdr"]:.4g}' if isinstance(r["tdr"],(int,float)) else "未评估"
                supplement+=(f'<tr><td><b>{html(r["gene"])}</b><br>{html(r["sv_id"])}<br>{html(r["caller_id"])}</td>'
                    f'<td>{html(r["disease"])} · {html(r["disease_id"])}<br>{html(r["inheritance"])} · GT {html(r["genotype"])}{ar}</td>'
                    f'<td>{html(r["technical_tier"])} · {af}<br>{basis} · TDR {tdr} · MoDs {html(mods)}</td>'
                    f'<td>{html(r["group_support"])}<details><summary>证据来源</summary>{html(r["source"])}</details></td></tr>')
            supplement+='</tbody></table></div>'
        supplement+=(f'<p>区间命中 {audit.get("matched",0)} 个事件，可进入注释 {audit.get("eligible",0)} 个，'
                     f'提前跳过 {audit.get("skipped",0)} 个，全部目标基因均有注释 {audit.get("complete",0)} 个，技术筛选后 {audit.get("technical_pass",0)} 个，'
                     f'频率筛选后 {audit.get("af_pass",0)} 个。缺失注释不能排除疾病。</p>'
                     '<p><a href="syndrome_review.tsv">补充复核表</a> · <a href="syndrome_audit.tsv">逐事件筛选记录</a></p>')
    raw=context.get('_raw_stats',{})
    held=[r for r in findings if r.get('original_tier',r['tier'])!=r['tier']]
    urgent=[r for r in held if r['routing']=='depth_pending' or r['reviewed_sources'] or r['clinvar_hints'] or r['original_tier'].startswith('C1')]
    breakpoints=[r for r in held if r['routing']=='breakpoint_pending']
    recheck=''
    if held:
        conclusion+=f"另有 {len(held)} 项需核对背景或技术证据，其中 {len(urgent)} 项优先补证。"
        recheck=(f'<h2>独立补证与冲突复核</h2><p>转出主表 {len(held)} 项，其中原始背景复现 {raw["recurrent"]} 项。'
                 '汇总计数已按样本去重。已载入队列内同型双向重叠至少 90% 的样本比例达到 1% 即提示。'
                 '复现率不等于人群等位基因频率，不能单独判定良性或伪影。'
                 '<a href="clinical_recheck.tsv">逐条核查原因和原分级</a></p>')
        if breakpoints:recheck+=f'<details><summary>仅疾病组相关的断点待核（{len(breakpoints)} 项）</summary>'+table(breakpoints,True)+'</details>'
        if urgent:recheck+='<h3>优先补证</h3>'+table(urgent,True)
    burden=''
    if '_burden' in context:
        bc=Counter(context['_burden']['counts'])
        burden=(f'<details><summary>全表质控 · 频率初筛 {bc["screen"]} 项，其中无背景匹配 {bc["unmatched"]} 项</summary>'
                f'<p>蛋白编码基因外显子或整基因相交且 TDR &gt; 0.25 共 {bc["high_tdr"]} 项。'
                f'低频匹配 {bc["high_tdr_low_AF"]}，频率未确定 {bc["high_tdr_unresolved"]}，待复核 {bc["high_tdr_review"]}。'
                '未匹配不代表罕见。模糊相似、原始复现和抽样深度分别记录，不能单项排除致病性。精确和模糊背景分列。可靠深度反证或基因型不符触发复核，深度支持不自动升级。</p>'
                '<a href="sv_burden_audit.tsv">逐事件证据</a> · <a href="integrated_candidates.tsv">综合筛选候选（含频率未定）</a> · <a href="dual_windows.tsv">双口径窗口</a> · <a href="rd_calibration.tsv">GC与深度校准</a> · <a href="rd_segments.tsv">局部分段</a> · <a href="recurrent_review.tsv">仅因复现待核</a> · <a href="sv_burden_focus.tsv">功能初筛复核线索</a> · <a href="sv_burden.json">分型统计</a></details>')
    if '_coding' in context:
        core=context['_coding']
        burden=(f'<details><summary>编码区与剪接复核 · 核心缺失 {core["core"]} 项</summary>'
            f'<p>200 bp 至不足 100 kb 的蛋白编码基因外显子或剪接区缺失中，综合筛选保留 {core["core_retained"]} 项。PR 与 SR 均支持 {core["core_dual"]} 项，断点、基因型与深度一致且通过综合筛选 {core["core_joint"]} 项，'
            f'其中 {core["core_pending_af"]} 项频率未定。计数包含技术复核线索，不代表致病例数。'
            '核查 CDS、剪接边界、主要转录本及第二等位基因。重叠缺失未定相，重复需核实方向和插入位置。'
            'GIAB 标记提示局部困难，未命中不能保证可检测。'
            '<a href="core_del_review.tsv">核心缺失及补证顺序</a> · <a href="coding_review.tsv">全部功能复核线索</a></p></details>')+burden
    if '_locus_stats' in context:
        summary=context['_locus_stats']
        mask_note={'reference_gaps':'已核对参考缺口','user_only':'仅补充用户掩码','missing':'未补充参考缺口'}.get(summary['supplement'],'历史深度回放，未重测参考缺口')
        burden+=f'<p><a href="locus_review.tsv">逐位点可检测性</a> · GIAB v3.3 困难区，{mask_note}。性染色体非 PAR 深度模型 {html(summary["profile"]["model"])}，不用于核型判定。背景逐位点可检测分母未知。</p>'
    if not recurrence.EXTENDED:
        burden+='<p>原始调用复现仅评估 1KG（196 份）。GTEx 原始复现未评估，空白不代表 0。频率初筛仍使用原有多队列汇总参考。</p>'
    page = f"""<!doctype html>
<html lang="zh-CN"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>PathoSV 临床辅助复核</title>
<style>body{{font:16px/1.55 system-ui,sans-serif;margin:2em auto;max-width:1200px;padding:0 1em;color:#172939}}
h1,h2{{color:#154555}}table{{border-collapse:collapse;width:100%}}th,td{{padding:.55em;text-align:left;
vertical-align:top;border-bottom:1px solid #d8e2e6;overflow-wrap:anywhere}}th{{background:#edf6f6}}
.summary{{padding:1em;background:#edf6f6;border-left:4px solid #2b7375}}details{{margin-top:1.4em}}a{{color:#155c75}}
.scroll{{overflow:auto}}</style>
<h1>PathoSV 临床辅助复核</h1>
<p>样本 {html(status["sample_alias"])} · {html(status["assembly"])} · 组织 {html(status["tissue"])} · 版本 {html(status["release"])}</p>
<p>MoDs 参考列 {html(status.get("tissue_mapping",{}).get("mods") or ("该组织无参考" if status.get("mods")=="tissue_not_in_reference" else "未记录"))} · 映射方式 {html(status.get("tissue_mapping",{}).get("match"))}</p>
<div class="summary"><strong>结论</strong><p>{html(conclusion)}</p>
<p>疾病 {html(context["disease"])} · HPO {html(", ".join(context["hpo"]))} · 阴性 HPO {html(", ".join(context["excluded_hpo"]))} · 面板或证据版本 {html(context["version"])} · 临床知识版本 {html(context.get("knowledge", {}).get("version"))}</p>
<p>知识库匹配 {scope["knowledge_matches"]} 条 · 病例面板匹配 {scope["supplied_matches"]}/{scope["supplied_entries"]} 条 · 合计涉及 {scope["matched_genes"]} 个去重基因，其中满足表型或疾病条件且遗传方式相容 {scope["eligible_genes"]} 个。未匹配 HPO {html(missing)}</p>
<details><summary>知识来源与范围</summary><p style="overflow-wrap:anywhere">{html(source)}</p>
<p>疾病名称、别名和 HPO 按精确值匹配。计数含辅助表型及已收录疾病组的下属条目。阴性表型仅提示复核。基因级剂量分数须核对疾病编号和遗传方式。</p></details>
<p>实验室样本质控 {html({"pass":"通过","fail":"未通过","not_assessed":"未提供"}[context["sample_qc"]])} ·
<a href="alignment_qc.json">测序比对质控</a> · ClinVar 资源 {html(snapshot)}</p></div>
<h2>重点临床候选与待验证线索</h2><div class="scroll">{table(primary,True)}</div>
{burden}
{recheck}
{supplement}
{evidence_kb.section(context.get("_kb_summary"))}
<details><summary>研究候选与技术冲突附录（{len(other)} 项）</summary><div class="scroll">{table(other)}</div></details>
<p><a href="{TABLE}">临床复核表</a> · <a href="PathoSV_report.html">完整技术报告</a> ·
<a href="sv_technical_evidence.tsv">逐条技术证据</a></p>
<p>C1–C4 为复核分流。致病级别和验证结果由实验室判定。短读长 WGS 的覆盖及比对限制影响复杂、重复和非编码变异的评估。</p>
</html>"""
    (output / REPORT).write_text(page, encoding="utf-8")
    return {"raw_recurrence":raw,"syndrome_review":group_stats,"single_ar_primary":primary_ar,"single_ar_appendix":single_ar-primary_ar,"coverage": scope, "conclusion": conclusion, "single_ar_events": single_ar,
            "categories": counts, "protected_events": protected_count, "patient_context_present": case_scope,
            "sample_qc": context["sample_qc"], "clinvar_snapshot": snapshot, "knowledge": context.get("knowledge")}


def merge_annotations(functional_annotations):
    merged = defaultdict(dict)
    for path in functional_annotations:
        for row in read_rows(path):
            gene = row.get("SYMBOL")
            if gene in {"", "-", None}:
                continue
            item = merged[eligible_key(row)].setdefault(gene.upper(), {"tdr": None, "mods": None, "exon_hit": False})
            if row.get("MANE") in {"MANE","OTHER","-"}:
                item.setdefault("mane",set()).add(row["MANE"])
            item["exon_hit"] |= row.get("Consequence") in {"Overlap exon", "Overlap all gene"}
            value = row.get("TDR_raw")
            if value not in {"", "-", None} and 0 <= float(value) <= 1:
                item["tdr"] = max(float(value), item["tdr"] if item["tdr"] is not None else 0.0)
            if row.get("MODS") not in {"", "-", None, "NAN"}:
                item["mods"] = row["MODS"]
    return merged


def branch_frequencies(output):
    af_matches = output / "details/background_match_counts.tsv"
    match_counts = {(r["CHROM"], int(r["START"]), int(r["END"]), r["SVTYPE"]): int(r["match_count"])
                    for r in read_rows(af_matches)} if af_matches.is_file() else {}
    background = {eligible_key(row): row["Background_AF"]
                  for row in read_rows(output / "pathosv_background_af_annotation.txt")}
    return match_counts,background


def write_findings(output, protected, functional_annotations, status, context, snapshot):
    panel, _ = group_context(context)
    research = {(row["chromosome"], int(row["start_1based"]), int(row["end_1based"]),
                 row["sv_type"], row["caller_id"]): row for row in read_rows(output / "candidate_svs.tsv")}
    evidence = {technical_key(row): row for row in read_rows(output / "sv_technical_evidence.tsv")}
    if context.get('_burden'):
        from . import locus
        locus.review(output,context)
    merged = merge_annotations(functional_annotations)
    match_counts,background=branch_frequencies(output)
    findings = []
    for key in research.keys() | protected.keys():
        record, hits, positive, reviewed, matches = protected.get(key, (evidence.get(key, {}), [], (), [], []))
        chrom, pos, end, kind, ident = key
        gene_stats = merged.get(key, {})
        match_count = match_counts.get(key[:4])
        af_text = background.get(key, "")
        af = float(af_text) if af_text and match_count != 0 else None
        if af is not None and not 0 <= af <= 1:
            af = None
        af_status = "matched" if match_count and match_count > 0 and af is not None else "no_match" if match_count == 0 else "not_assessed"
        (tier, relevance, mechanisms, modes, reason, verification, disease_genes, review_flags,
         mechanism, phase, phase_source) = classify(
            key, record, hits, positive, reviewed, matches, context, panel, af, gene_stats, af_status)
        if context["sample_qc"] == "fail" and tier == "C2":
            reason += "，样本质控未通过"
        genes = set(gene_stats) | {hit[0] for hit in hits} | {entry["gene"].upper() for entry in reviewed}
        original = research.get(key, {})
        scores = [item["tdr"] for item in gene_stats.values() if item["tdr"] is not None]
        if original:
            scores = [float(original["max_tdr"])]
        gene_evidence = []
        for gene in sorted(disease_genes):
            item = gene_stats.get(gene, {})
            tdr = f'{item["tdr"]:.6g}' if item.get("tdr") is not None else "未评估"
            mods = item.get("mods") or {"tissue_not_in_reference": "该组织无参考",
                                        "annotated": "该基因无可用值"}.get(status.get("mods"), "未评估")
            mane = ",".join(sorted(item.get("mane",()))) or "未评估"
            gene_evidence.append(f"{gene} TDR {tdr} / MoDs {mods} / 转录本标记 {mane}")
        disease_sources = {f"{gene} {policy['disease']} [{match}] {policy['source']}" for gene in disease_genes
                           for policy, match in panel[gene] if match != "panel_overlap"}
        hpo = set(context["hpo"]) & {hp for hit in hits for policy, _ in panel[hit[0]] for hp in policy["hpo"]}
        for gene in disease_genes:
            for policy, match in panel[gene]:
                if match == "panel_overlap":
                    continue
                d = policy.get("dosage_review")
                if d:
                    details = [k + "=" + v[0] + " " + (v[1] or "-") + " PMID " + (",".join(v[2]) or "-")
                               for k,v in (("HI",d["HI"]),("TS",d["TS"]))]
                    disease_sources.add(gene+" ClinGen "+d["date"]+" "+" / ".join(details))
        if kind == "BND" and record.get("partner_chromosome"):
            verification += f"；伙伴端 {record['partner_chromosome']}:{record['partner_pos_1based']} MATEID {record['mate_id']} {record['structure']}"
        findings.append({
            "tier": tier, "sv_id": f"{chrom}-{pos}-{end}-{kind}", "caller_id": ident,
            "chromosome": chrom, "start_1based": pos, "end_1based": end, "sv_type": kind,
            "gt": record.get("gt", ""), "genes": ",".join(sorted(genes)), "patient_relevance": relevance,
            "mechanism": mechanisms, "inheritance": modes, "technical_tier": record.get("technical_tier", ""),
            "technical_flags": record.get("technical_flags", ""), "depth_evidence": record.get("depth_evidence", ""),
            "normalized_depth_ratio": record.get("normalized_depth_ratio", ""), "population_af": background.get(key, ""),
            "max_tdr": f"{max(scores):.6g}" if scores else "", "matched_hpo": ",".join(sorted(hpo)),
            "clinvar_snapshot": snapshot,
            "clinvar_hints": ",".join(sorted({entry["ALLELEID"] + " " + entry["CLNSIG"] for entry in matches})),
            "reviewed_sources": "; ".join(sorted({entry["source"] for entry in reviewed})),
            "disease_genes": ",".join(sorted(disease_genes)), "disease_gene_evidence": "; ".join(gene_evidence),
            "review_flags": ",".join(review_flags),
            "population_af_status": af_status,
            "mechanism_fit": mechanism, "phase": phase, "phase_source": phase_source,
            "disease_gene_sources": "; ".join(sorted(disease_sources)),
            "population_match_count": "" if match_count is None else match_count,
            "breakpoint_context": record.get("breakpoint_context", "not_assessed"),
            "selection": "research_and_protected" if original and key in protected else "research" if original else "protected",
            "reason": reason, "verification": verification,
        })
    branch=merge_annotations(context.get("_target_paths",[]))
    for key,items in merged.items():
        branch[key].update(items)
    recurrence.apply(output,context,findings,branch)
    findings.sort(key=lambda row: (row["tier"], row["chromosome"], row["start_1based"], row["caller_id"]))
    write_tsv(output / TABLE, FIELDS, findings)
    extra=syndrome.screen(context,evidence,branch,match_counts,background,
                          rows(context["_gene_ref"]) if context.get("_gene_ref") else (),HIGH_AF_REVIEW,FUNCTIONAL_TDR)
    for r in extra:
        ch,a,z,k=r['sv_id'].split('-')
        if recurrence.block(context,(ch,int(a),int(z),k,r['caller_id'])):r['queue']='appendix_recurrent'
        if r['queue']=='review' and (ch,int(a),int(z),k,r['caller_id']) in context.get('_rd_hold',set()):r['queue']='appendix_depth_review'
    audit_branch(output,context,evidence,branch,match_counts,background,extra)
    write_tsv(output/syndrome.TABLE,syndrome.FIELDS,extra)
    if context.get("_kb_folder"):
        context["_kb_summary"]=evidence_kb.review(output,context,context["_kb_folder"],context.get("_panel_id"))
        if "_front" in context:
            baseline={(r["chromosome"],int(r["start_1based"]),int(r["end_1based"]),r["sv_type"],r["caller_id"]):r["tier"] for r in findings}
            context["_kb_summary"]["candidates"]=kb_candidates.finish(output,context,evidence,branch,match_counts,background,baseline)
    if context.get('_burden'):
        from .core_review import build
        paths=list(functional_annotations)+list(context.get('_target_paths',[]))+list(context.get('_front',{}).get('paths',[]))
        context['_coding']=build(output,paths,findings,extra,context['sample_qc']=='fail',context['_loci'])
    result=report(output, findings, context, status, snapshot, len(protected),extra)
    if '_coding' in context:
        result['coding_review']=context['_coding']
        result['locus_evidence']=context['_locus_stats']
    if context.get("_kb_summary"):
        result["evidence_kb"]=context["_kb_summary"]
    return result


def audit_branch(output, context, evidence, branch, counts, background, extra):
    """Record one row per event. A gene overlap does not establish callability."""
    matches=context.get("_syndrome_pairs",{})
    eligible=context.get("_syndrome_calls",{})
    pending=context.get("_pending",set())
    queues=defaultdict(set)
    for row in extra:
        queues[row["sv_id"],row["caller_id"]].add(row["queue"])
    skipped=context.get("_skipped",{})
    stats=Counter(dict(skipped=len(skipped),matched=len(matches),eligible=len(eligible),pending=len(pending),
                       annotated=0,complete=0,technical_pass=0,af_pass=0,review=0,appendix=0,
                       targeted=0,missing=0,matched_pairs=0,annotated_pairs=0))
    records=[]
    for key,genes in sorted(matches.items()):
        chrom,start,end,kind,ident=key
        sv=f"{chrom}-{start}-{end}-{kind}"
        present=genes.intersection(branch.get(key,{}))
        stats["matched_pairs"]+=len(genes)
        stats["annotated_pairs"]+=len(present)
        route="ineligible"
        if key in eligible:
            if present:
                stats["annotated"]+=1
                stats["complete"]+=present==genes
            else:
                stats["missing"]+=1
            if key in pending and key not in skipped and context.get("_target_paths"):
                stats["targeted"]+=1
            gate=syndrome.gate(key,evidence.get(key,{}),counts,background,HIGH_AF_REVIEW)
            if context["sample_qc"]=="fail":
                route="qc_failed"
            elif key in skipped:
                route="skipped_"+skipped[key]
            elif not present:
                route="missing_annotation"
            elif gate=="technical":
                route="technical_filter"
            else:
                stats["technical_pass"]+=1
                if gate=="frequency":
                    route="frequency_filter_or_unknown"
                else:
                    stats["af_pass"]+=1
                    q=queues.get((sv,ident),set())
                    route="review" if "review" in q else "appendix" if q else "functional_filter"
                    if q:stats[route]+=1
        records.append(dict(sv_id=sv,caller_id=ident,matched_genes=",".join(sorted(genes)),
                            annotated_genes=",".join(sorted(present)),missing_genes=",".join(sorted(genes-present)),
                            eligible=int(key in eligible),pending=int(key in pending),route=route))
    stats["review_assertions"]=sum(r["queue"]=="review" for r in extra)
    stats["appendix_assertions"]=len(extra)-stats["review_assertions"]
    context["_branch_stats"]={"audit":dict(stats),"annotation_mode":context.get("_annotation_mode","full")}
    write_tsv(output/"syndrome_audit.tsv",("sv_id","caller_id","matched_genes","annotated_genes",
              "missing_genes","eligible","pending","route"),records)
