"""Reference-expression hypotheses only. No writes to clinical tiers or SV calls."""
import csv
import math
from collections import defaultdict
from html import escape as esc
import numpy as np
from . import exploration, shortlist_qc as qc
from . import clinical_triage as ct, review_visual as vis, tissue_map

FILES = {"research_screen":"research_screen.tsv", "research_top3": "research_top3.tsv", "reverse_tissues": "reverse_tissues.tsv", "reverse_diseases": "reverse_diseases.tsv"}
KEY = "CHROM START END SVTYPE Call_ID SYMBOL ENSG".split()
TISSUE = "rank tissue affected_tpm total_tpm tdr relative_tpm score eligible mods".split()
FIELDS = ("rank disposition reasons disease_id disease inheritance mechanism strength source hpo_check "
          "context tissue_group tissue affected_tpm total_tpm tdr score mods profile gt technical "
          "rd_state af_status strict_af review MIM ClinVar_match_status").split()
# Tissue-to-group links are explicit hypotheses. Membership comes from the
# release's MONDO index. Missing links are neutral, never negative evidence.
LINKS = {
    "Retina": ("inherited retinal disease", "retinopathy"),
    "Brain-Cerebell": ("hereditary ataxia", "cerebellar ataxia"),
    "Brain-": ("brain disease", "epilepsy"),
    "Heart-": ("cardiomyopathy", "heart disease"),
    "Muscle-Skeletal": ("myopathy", "muscular dystrophy"),
    "Kidney-": ("kidney disease",), "Liver": ("liver disease",),
    "Lung": ("lung disease",), "Thyroid": ("thyroid disease",),
    "Nerve-Tibial": ("peripheral neuropathy",), "Whole_Blood": ("blood disease",),
}


def rank_tissues(tissues, total, affected, mods):
    """Joint ranking. An undefined denominator has no score or rank."""
    rows = []
    peak = max(total, default=0)
    for tissue, n, d in zip(tissues, affected, total, strict=True):
        if not math.isfinite(n+d) or n < 0 or d < 0 or n > d + 1e-9*max(1,d):
            raise ValueError("Inconsistent transcript TPM")
        tdr = min(1., n/d) if d else None
        relative = d/peak if peak else 0.
        # Saturating absolute effect plus gene-relative expression. No
        # dependence on other genes in the CNV or other samples in a run.
        score = tdr * math.sqrt(relative * n/(n+10.)) if d else None
        rows.append(dict(tissue=tissue, affected_tpm=n, total_tpm=d, tdr=tdr,
                         score=score, relative_tpm=relative, mods=mods.get(tissue),
                         eligible=int(bool(d and n >= 1 and tdr > ct.FUNCTIONAL_TDR))))
    rows.sort(key=lambda r: (-r["eligible"], r["score"] is None, -(r["score"] or 0),
                             -r["affected_tpm"], r["tissue"]))
    for i, row in enumerate(rows, 1):
        row["rank"] = i if row["score"] is not None else None
    return rows


def resources(refs, genes, mane=None):
    ids, exons, tags, expr, ts = vis.load(refs["exon"].parent, genes)
    if mane is not None: mane.update(tags)
    if len(set(ts)) != 55 or len(ts) != 55:
        raise ValueError("Expected the pinned 55-tissue matrix")
    mods = {}
    with refs["mods"].open(encoding="utf8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        cols = {t: tissue_map.resolve(t, reader.fieldnames[1:])["mods"] for t in ts}
        for r in reader:
            if r["ENSG"] in exons:
                mods[r["ENSG"]] = {t: float(r[c]) for t,c in cols.items()
                    if c and r[c] not in ("", "-", "NA", "NAN") and math.isfinite(float(r[c]))}
    # X/Y pseudoautosomal loci can share ENSG and ENST. Never pool them.
    chroms = defaultdict(set)
    for (_, chrom), g in ids.items():
        chroms[g].add(chrom)
    for g, chromosomes in chroms.items():
        if len(chromosomes) > 1:
            exons.pop(g, None)
    return ids, exons, expr, ts, mods


def profile(a, db):
    ids, exons, expr, tissues, mods = db
    g = a["ENSG"]
    ex, v = exons.get(g), expr.get(g)
    if not ex or not v or ids.get((a["SYMBOL"], a["CHROM"])) != g or set(ex) != set(v):
        return []
    start, end = int(a["START"]), int(a["END"])
    hit = [i for i in v if any(right > start and left < end for left,right in ex[i])]
    if not hit:
        return []
    matrix = np.asarray(list(v.values()))
    if not np.isfinite(matrix).all() or (matrix < 0).any():
        return []
    return rank_tissues(tissues, matrix.sum(axis=0), np.sum([v[i] for i in hit], axis=0),
                        mods.get(g, {}))


def pairs(tech, annotations):
    events = {ct.eligible_key(r): r for r in tech if r["baseline_pass"] == "1"}
    seen = set()
    for a in annotations:
        k = ct.eligible_key(a)
        if (k not in events or a["GENE_TYPE"] != "protein_coding" or
                a["Consequence"] not in {"Overlap exon", "Overlap all gene"} or
                (k, a["ENSG"]) in seen):
            continue
        seen.add((k, a["ENSG"]))
        yield events[k], a


def gate(r):
    if r["SVTYPE"] != "DEL":
        return "structure_only"
    if int(r["size"]) >= ct.LARGE_CNV:
        return "large_event"
    if r["focus"] not in ("low_AF", "unresolved") or r["hold"] or r["genotype_fit"] == "mismatch":
        return "technical_review"
    return ""


def index(case):
    by_gene = defaultdict(list)
    for entry in case.get("_reverse_panel", []):
        by_gene[entry["gene"].upper()].append(entry)
    for entry in case["panel"]:
        if entry not in by_gene[entry["gene"].upper()]:
            by_gene[entry["gene"].upper()].append(entry)
    return by_gene


def group_hint(case, aliases, rows):
    for row in rows:
        if not row["eligible"] or row["score"] < .5 * rows[0]["score"]:
            continue
        for prefix, groups in LINKS.items():
            if row["tissue"].startswith(prefix):
                for group in groups:
                    if aliases.intersection(case.get("_reverse_groups", {}).get(group, ())):
                        return row["tissue"] + " / " + group
    return ""


def evaluate(case, r, a, rows, tissue, policy):
    p = policy or {}
    hpo = set(p.get("hpo", ()))
    aliases = set(p.get("disease_aliases", ()))
    disease_id = next(iter(sorted(x for x in aliases if x.startswith("MONDO:"))), "")
    relation = ct.context_relevance(case, p) if p else "none"
    selected = rows[:3] if tissue == "AUTO" else [x for x in rows if x["tissue"] == tissue]
    target = selected[0] if selected else {}
    hint = group_hint(case, aliases, selected) if selected else ""
    mech, inh = p.get("mechanism",""), p.get("inheritance","")
    strength = p.get("gene_disease_evidence", "")
    gt = r["gt"].replace("|","/")
    reasons = []
    if gate(r):
        reasons.append(gate(r))
    elif not rows:
        reasons.append("unverified_transcripts")
    elif not target.get("eligible"):
        reasons.append("low_expression_or_TDR")
    if case["sample_qc"] == "fail":
        reasons.append("sample_qc_failed")
    if r["integrated_technical"] != "high_confidence":
        reasons.append("limited_technical")
    if not p:
        reasons.append("no_gene_disease_record")
    else:
        if strength not in ("strong","definitive"):
            reasons.append("insufficient_association")
        if case["disease"] and relation not in ("disease_match","disease_group"):
            reasons.append("outside_disease")
        elif not case["disease"] and case["hpo"] and len(hpo.intersection(case["hpo"])) < 2:
            reasons.append("insufficient_HPO")
        if hpo.intersection(case["excluded_hpo"]):
            reasons.append("excluded_HPO_overlap")
        if mech not in ("HI","unknown","biallelic_LoF") or (mech=="biallelic_LoF" and inh!="AR"):
            reasons.append("mechanism_review")
        if (mech == "HI" and inh == "AR") or (mech=="biallelic_LoF" and inh!="AR"):
            reasons.append("inheritance_mechanism_mismatch")
        if inh == "unknown" or case["inheritance"] not in ("unknown", inh):
            reasons.append("inheritance_review")
        if inh == "XL":
            reasons.append("check_X_ploidy")
        if gt not in ("0/1","1/0","1/1"):
            reasons.append("check_GT")
        if inh == "AR" and gt != "1/1":
            confirmed = any(x["caller_id"] == r["Call_ID"] and x["gene"].upper() == p["gene"].upper()
                and ct.term(x["disease"]) == ct.term(p["disease"]) and x["phase"] == "in_trans"
                and x["second_allele_review"] == "P_LP" and x["second_allele_id"] != r["Call_ID"]
                for x in case["allelic_evidence"])
            if not confirmed:
                reasons.append("check_second_allele_and_phase")
        if not hint and mech == "unknown" and not case["disease"] and not case["hpo"]:
            reasons.append("gene_only")
    active = [x["tdr"] for x in rows if x["total_tpm"] >= 1]
    pattern = ("insufficient" if len(active)<2 else "broad" if min(active)>=.9
               else "variable" if max(active)-min(active)>=.25 else "similar")
    result = {k:a.get(k,"") for k in KEY + ["MIM","ClinVar_match_status"]}
    result.update({k:target.get(k) for k in ("tissue","affected_tpm","total_tpm","tdr","score","mods")})
    result.update(rank=None, disposition="appendix" if reasons else "eligible", reasons=";".join(reasons),
        disease_id=disease_id, disease=p.get("disease",""), inheritance=inh, mechanism=mech,
        strength=strength, source=p.get("source",""), hpo_check=";".join(sorted(hpo-set(case["hpo"])-set(case["excluded_hpo"]))),
        context=relation, tissue_group=hint, profile=pattern, gt=gt, technical=r["integrated_technical"],
        rd_state=r["rd_state"], af_status=r["focus"], strict_af=r["strict_af"], review=r["review"])
    result["matched_hpo"] = " ".join(sorted(hpo.intersection(case["hpo"])))
    return result


def priority(r):
    return (r["disposition"]=="appendix", r["reasons"] not in ("","gene_only"), r["context"]!="disease_match",
            r["mechanism"] not in ("HI","biallelic_LoF"), r["strength"]!="definitive",
            r["rd_state"]!="supports", r["af_status"]!="low_AF",
            not r["tissue_group"], -(r["score"] or 0), r["SYMBOL"], r["Call_ID"],
            r["disease_id"], r["disease"], r["inheritance"])


def analyze(inputs, db, case, tissue, panel, cache=None, screens=None):
    profiles, candidates = {}, []
    for r,a in inputs:
        k = tuple(a[x] for x in KEY)
        if gate(r):
            rows = []
        else:
            key = k[:4] + k[5:]
            if cache is not None and key in cache:
                rows = cache[key]
            else:
                rows = profile(a, db)
                if cache is not None:
                    cache[key] = rows
        if rows:
            profiles[k] = rows
        for p in panel.get(a["SYMBOL"].upper()) or [None]:
            item=evaluate(case,r,a,rows,tissue,p)
            if screens is not None:
                item.update(screens[k])
                if item["screen_flags"]:
                    item["disposition"]="appendix"
                    item["reasons"]=";".join(filter(None,[item["reasons"],item["screen_flags"]]))
            candidates.append(item)
    shown, unique, events, ranks = [], {}, set(), {}
    for c in sorted(candidates,key=priority):
        key = (c["Call_ID"],c["ENSG"],c["disease_id"] or ct.term(c["disease"]),c["inheritance"],c["mechanism"])
        if key in unique:
            last = unique[key]
            if c["source"] != last["source"]:
                last["source"] += " | " + c["source"]
            continue
        unique[key] = c
        if c["disposition"] == "appendix":
            continue
        c["rank"] = ranks.setdefault(key[:2],len(ranks)+1)
        if len(shown) < 3 and key[0] not in events:
            c["disposition"] = "shown"
            shown.append(c)
            events.add(key[0])
    candidates = list(unique.values())
    exploration.shortlist(profiles, candidates, shown, case, LINKS)
    return profiles, candidates, shown


def number(x):
    return "未评估" if x is None else f"{x:.3f}"


def chart(rows, tissue):
    peak = max(x["total_tpm"] for x in rows) or 1
    bars, details = [], []
    for i, x in enumerate(rows):
        left = 24 + 13*i
        color = "#b44d20" if x["tissue"] == tissue else "#057872" if x["eligible"] else "#99acb7"
        text = esc(x["tissue"]) + " · TDR " + number(x["tdr"]) + " · 受影响 / 总 TPM " + number(x["affected_tpm"]) + " / " + number(x["total_tpm"])
        h = 63*(x["tdr"] or 0)
        d, n = (63*x[k]/peak for k in ("total_tpm","affected_tpm"))
        bars.append(f"<g><title>{text}</title>"+vis.rect(left,82-h,10,h,color)
                    +vis.rect(left,174-d,10,d,"#d6e2e8")+vis.rect(left,174-n,10,n,color)+"</g>")
        cls = ' class="sel"' if x["tissue"] == tissue else ""
        details.append(f'<tr{cls}><td>{esc(x["tissue"])}</td>'+''.join(
            "<td>"+number(x[k])+"</td>" for k in ("tdr","affected_tpm","total_tpm","score","mods"))+'</tr>')
    svg = vis.svg(183,vis.tx(24,13,"TDR   0 – 1")+vis.tx(24,104,f"TPM   0 – {peak:.2f}")+"".join(bars))
    return ('<div class="sc">'+svg+'</div><small>55 个组织按联合排序对齐。上图为 TDR，下图为受影响 TPM，浅底为总 TPM。橙色标出本次组织，灰色为未入选。鼠标悬停可看数值。</small>'
            '<details><summary>查看 55 个组织的表达量、TDR 和 MoDs</summary><div class="sc"><table><thead><tr><th>组织</th><th>TDR</th><th>受影响 TPM</th><th>总 TPM</th><th>排序分</th><th>MoDs</th></tr></thead><tbody>'
            +''.join(details)+'</tbody></table></div></details>')


def leads(candidates):
    return sorted((x for x in candidates if x["research_status"]=="lead"),
                  key=lambda x:x["research_rank"])


def render(case, status, profiles, candidates, shown, checks=()):
    return exploration.render(case, status, profiles, candidates, leads(candidates), chart, checks)


def run(output, annotation, case, status, refs, alignment=None):
    burden=list(ct.read_rows(output/'sv_burden_audit.tsv'))
    pairs_in=list(pairs(burden,ct.read_rows(annotation)))
    genes = {a["SYMBOL"] for r,a in pairs_in if not gate(r)}
    mane={}
    db = resources(refs, genes, mane) if genes else None
    screens=qc.scan(pairs_in,burden,db[1] if db else {},mane,alignment)
    ct.write_tsv(output/'research_screen.tsv',KEY+["strict_af","rd_state","rd_qc","q0_ratio","q20_ratio","corrected_q0","corrected_q20","SR","imprecise"]+qc.FIELDS,
                 (dict({k:a[k] for k in KEY},**{k:r[k] for k in ("strict_af","rd_state","rd_qc","q0_ratio","q20_ratio","corrected_q0","corrected_q20","SR","imprecise")},**screens[exploration.gene_key(a)]) for r,a in pairs_in))
    stats=dict(version=qc.VERSION,sha256=qc.SHA,screened_pairs=len(screens),
               flagged_pairs=sum(bool(x['screen_flags']) for x in screens.values()))
    profiles, candidates, shown = analyze(pairs_in,db,case,status["tissue"],index(case),screens=screens)
    ct.write_tsv(output/FILES["reverse_tissues"],KEY+TISSUE,
                 (dict(zip(KEY,k),**row) for k,rows in profiles.items() for row in rows))
    checks = exploration.structure_checks(candidates,ct.rows(refs["gene"]),case)
    fields = KEY+FIELDS+exploration.EXTRA+qc.FIELDS
    ct.write_tsv(output/FILES["reverse_diseases"],fields,candidates)
    selected = leads(candidates)
    priority = "research_rank SYMBOL disease disease_id inheritance gt inheritance_note tissue tdr affected_tpm total_tpm score".split()
    ct.write_tsv(output/FILES["research_top3"], priority+[f for f in fields if f not in priority],selected)
    html = output/ct.REPORT
    page = html.read_text(encoding="utf8")
    marker = '<main id="review091">'
    if page.count(marker)!=1:
        raise ValueError("Clinical report anchor missing")
    page = page.replace('<nav>','<nav><a href="#reverse">科研探索 Top 3</a>',1)
    section = render(case,status,profiles,candidates,shown,checks)
    if status.get("report_visuals",{}).get("primary"):
        page = page.replace('</main>',section+'</main>',1)
    else:
        page = page.replace(marker,marker+section,1)
    html.write_text(page,encoding="utf8")
    if status["tissue"] == "AUTO":
        tech = output/'PathoSV_report.html'
        note = '<p style="padding:1em;background:#fff4dc">AUTO · 未指定组织，单组织 TDR 表不参与筛选。<a href="PathoSV_clinical_review.html#reverse">查看跨组织探索结果</a></p>'
        tech.write_text(tech.read_text(encoding="utf8").replace('<body>','<body>'+note,1),encoding="utf8")
    return dict(screen=stats,method="reference-expression-v1", research_method=exploration.VERSION, research_count=len(selected), structural_pairs=len({exploration.gene_key(x) for x in checks}), tissue=status["tissue"], pairs=len(pairs_in),
                profiles=len(profiles), shown=len(shown), rows=len(candidates), min_affected_tpm=1,
                tdr_gt=ct.FUNCTIONAL_TDR, expression_scale_tpm=10, max_events=3)
