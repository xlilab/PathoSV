"""Conservative technical triage for existing germline Manta calls."""
import argparse
import bisect
import csv
import gzip
import json
import math
import re
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from tempfile import NamedTemporaryFile

if __package__:
    from .sv_depth import depth_category, measure_cnv_depth
else:
    from sv_depth import depth_category, measure_cnv_depth

RULESET = "manta-germline-v4"
EVIDENCE = "sv_technical_evidence.tsv"
SUMMARY = "sv_technical_summary.json"
DEPTH_WINDOWS = "sv_depth_windows.tsv"
WINDOW_FIELDS = ("caller_id", "region", "chromosome", "start_0based", "end_exclusive",
                 "mean_depth", "event_depth_qc")
MIN_LARGE_CNV = 100_000
LARGE_EVENT = 10_000_000
BND_ALT = re.compile(r"^(?P<left>[^\[\]]*)(?P<bracket>[\[\]])(?P<chrom>[^\[\]]+):"
                     r"(?P<pos>[1-9]\d*)(?P=bracket)(?P<right>[^\[\]]*)$")
FIELDS = (
    "chromosome", "pos_1based", "end_1based", "caller_id", "sv_type", "sv_length_bp",
    "filter", "sample_filter", "gt", "qual", "gq", "pr_ref", "pr_alt", "sr_ref", "sr_alt",
    "breakpoint_context", "structure", "normalized_depth_ratio", "depth_evidence",
    "depth_source", "depth_qc", "local_depth_ratio", "local_depth_evidence", "local_depth_qc",
    "external_depth_ratio", "external_depth_evidence", "opposing_cnv_ids", "opposing_cnv_boundary_ids",
    "partner_chromosome", "partner_pos_1based", "mate_id", "technical_tier", "technical_flags",
)


def open_text(path):
    if path.suffix in {".gz", ".bgz", ".bgzf"}:
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open(encoding="utf-8")


def number(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) and result >= 0 else None


def counts(value):
    fields = (value or ".").split(",")
    if len(fields) == 2 and all(re.fullmatch(r"[0-9]+", item) for item in fields):
        return tuple(map(int, fields))
    return None, None


def integer(value):
    return int(value) if value and re.fullmatch(r"-?[0-9]+", value) else None


def breakpoint_span(pos, cipos):
    offsets = tuple(integer(item) for item in (cipos or "").split(","))
    if len(offsets) == 2 and None not in offsets and offsets[0] <= 0 <= offsets[1]:
        return pos + offsets[0], pos + offsets[1]
    return pos, pos


def points_to(partner, chrom, span):
    return partner[0] == chrom and span[0] <= partner[1] <= span[1]


def read_vcf(path, sample):
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("#CHROM\t"):
                header = line.rstrip("\r\n").split("\t")
                samples = header[9:]
                if not samples or len(set(samples)) != len(samples):
                    raise ValueError("Expected unique genotyped samples in the VCF.")
                if sample is None and len(samples) != 1:
                    raise ValueError("Specify --vcf-sample for a multisample VCF.")
                sample = sample or samples[0]
                if sample not in samples:
                    raise ValueError("The selected sample is absent from the VCF.")
                column = header.index(sample, 9)
                break
            if not line.startswith("#"):
                raise ValueError("VCF records appear before the #CHROM header.")
        else:
            raise ValueError("Missing VCF #CHROM header.")
        for line in handle:
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != len(header):
                raise ValueError("VCF record column count differs from the header.")
            chrom, pos, ident, ref, alt, qual, filters, info, form = fields[:9]
            pos = int(pos)
            if pos <= 0:
                raise ValueError("VCF POS must be positive.")
            annotations = dict(item.partition("=")[::2] for item in info.split(";"))
            fmt = dict(zip(form.split(":"), fields[column].split(":")))
            kind = annotations.get("SVTYPE", "")
            end = integer(annotations.get("END"))
            size = integer(annotations.get("SVLEN"))
            size = abs(size) if size is not None else None
            if kind in {"DEL", "DUP", "INV"} and end is not None and end > pos:
                size = end - pos
            elif kind == "INS" and size is None and re.fullmatch(r"[ACGTNacgtn]+", alt):
                size = max(0, len(alt) - len(ref))
            match = BND_ALT.fullmatch(alt) if kind == "BND" else None
            partner = None
            if match and bool(match["left"]) != bool(match["right"]):
                partner = (match["chrom"], int(match["pos"]), bool(match["left"]), match["bracket"])
            yield chrom, pos, ident, alt, qual, filters, annotations, fmt, kind, end, size, partner


def read_mask(path):
    """Index merged BED intervals so breakpoint lookups are logarithmic."""
    intervals = {}
    if path:
        with open_text(path) as handle:
            for line in handle:
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    continue
                chrom, start, end, *_ = line.split()
                start, end = int(start), int(end)
                if not 0 <= start < end:
                    raise ValueError("Mask BED requires 0 <= start < end.")
                intervals.setdefault(chrom, []).append((start, end))
    mask = {}
    for chrom, spans in intervals.items():
        starts, ends = [], []
        for start, end in sorted(spans):
            if ends and start <= ends[-1]:
                ends[-1] = max(end, ends[-1])
            else:
                starts.append(start)
                ends.append(end)
        mask[chrom] = starts, ends
    return mask


def breakpoint_context(mask, points):
    if mask is None:
        return "not_assessed"
    for chrom, pos in points:
        starts, ends = mask.get(chrom, ((), ()))
        index = bisect.bisect_right(starts, pos - 1) - 1
        if index >= 0 and pos - 1 < ends[index]:
            return "masked"
    return "clear" if all(chrom in mask for chrom, _ in points) else "not_assessed"


def read_depth(path):
    if not path:
        return {}
    ratios = {}
    with open_text(path) as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not {"caller_id", "normalized_depth_ratio"}.issubset(rows.fieldnames or ()):
            raise ValueError("Depth TSV requires caller_id and normalized_depth_ratio columns.")
        for row in rows:
            ident = row["caller_id"]
            ratio = number(row["normalized_depth_ratio"])
            if not ident or ident == "." or ident in ratios or ratio is None:
                raise ValueError("Depth TSV requires unique caller IDs and finite nonnegative ratios.")
            ratios[ident] = ratio
    return ratios


def opposing_cnvs(cnvs, boundary=None):
    """Find opposite calls sharing at least 80% of each event interval."""
    by_chrom = {}
    for ident, (chrom, start, end, kind) in cnvs.items():
        by_chrom.setdefault(chrom, []).append((start, end, kind, ident))
    links = {}
    for intervals in by_chrom.values():
        active = []
        for start, end, kind, ident in sorted(intervals):
            active = [other for other in active if other[1] > start]
            for other_start, other_end, other_kind, other_id in active:
                overlap = min(end, other_end) - start
                if kind == other_kind:
                    continue
                longest = max(end - start, other_end - other_start)
                if 5 * overlap >= 4 * longest:
                    links.setdefault(ident, []).append(other_id)
                    links.setdefault(other_id, []).append(ident)
                elif boundary is not None and 10 * overlap >= 7 * longest:
                    boundary.setdefault(ident, []).append(other_id)
                    boundary.setdefault(other_id, []).append(ident)
            active.append((start, end, kind, ident))
    return links


def assess(record, mates, mask, ratios, local_depth, duplicate_ids, opposing, boundary):
    chrom, pos, ident, alt, qual, filters, info, fmt, kind, end, size, partner = record
    pr_ref, pr_alt = counts(fmt.get("PR"))
    sr_ref, sr_alt = counts(fmt.get("SR"))
    gt, gq, qual = fmt.get("GT", "."), number(fmt.get("GQ")), number(qual)
    alternate = bool(re.fullmatch(r"[01](?:[/|][01])?", gt) and "1" in gt)
    points = [(chrom, pos)]
    if kind in {"DEL", "DUP", "INV"} and end is not None and end > pos:
        points.append((chrom, end))
    structure = "simple"
    if kind == "BND":
        mate_id = info.get("MATEID")
        mate = mates.get(mate_id)
        if partner:
            points.append(partner[:2])
        structure = "unresolved_breakend"
        if partner and mate and ident != mate_id and ident not in duplicate_ids and mate_id not in duplicate_ids:
            mate_chrom, mate_span, mate_partner, mate_of_mate = mate
            if (mate_partner and points_to(partner, mate_chrom, mate_span)
                    and points_to(mate_partner, chrom, breakpoint_span(pos, info.get("CIPOS")))
                    and mate_of_mate == ident
                    and partner[2] == (mate_partner[3] == "]")
                    and mate_partner[2] == (partner[3] == "]")):
                structure = "reciprocal_breakends"
    elif kind == "INV":
        structure = "two_inversion_orientations" if {"INV3", "INV5"} <= info.keys() else "inversion_requires_review"
    context = breakpoint_context(mask, points)
    external = ratios.get(ident) if kind in {"DEL", "DUP"} and ident not in duplicate_ids else None
    local, local_qc = local_depth.get(ident, (None, ""))
    local_evidence = ("not_assessed" if local is None else
                      depth_category(kind, local) if local_qc == "measured" else "inconclusive")
    external_evidence = depth_category(kind, external) if external is not None else "not_assessed"
    source, depth_qc, ratio = "", "", None
    depth = "not_assessed" if kind in {"DEL", "DUP"} else "not_applicable"
    if external is not None:
        source, depth_qc, ratio, depth = "external_tsv", "supplied", external, external_evidence
    elif local_qc:
        source, depth_qc, ratio, depth = "bam_local", local_qc, local, local_evidence
    conflicting_sources = {local_evidence, external_evidence} == {"supports", "discordant"}
    if conflicting_sources:
        depth, depth_qc = "discordant", "conflicting_sources"
    opposite = opposing.get(ident, ())
    near_opposite = boundary.get(ident, ())

    flags = []
    if filters != "PASS":
        flags.append("caller_not_pass")
    sample_filter = fmt.get("FT", ".")
    if sample_filter not in {"PASS", "."}:
        flags.append("sample_not_pass")
    if not alternate:
        flags.append("no_called_alt_genotype")
    if "," in alt or kind not in {"DEL", "DUP", "INV", "INS", "BND"}:
        flags.append("unsupported_type_or_alleles")
    if kind in {"DEL", "DUP", "INV"} and (end is None or end <= pos):
        flags.append("invalid_interval")
    hard_review = bool(flags)
    if pr_alt is None or sr_alt is None:
        flags.append("read_support_missing")
    if (pr_alt or 0) == (sr_alt or 0) == 0:
        flags.append("no_observed_alt_read_support")
        hard_review = True
    if not ((sr_alt or 0) >= 3 and (pr_alt or 0) >= 3):
        flags.append("limited_dual_read_support")
    if qual is None or gq is None or qual < 20 or gq < 20:
        flags.append("low_or_missing_qual_gq")
    if "IMPRECISE" in info:
        flags.append("imprecise")
    if context == "masked":
        flags.append("masked_breakpoint")
    if structure in {"unresolved_breakend", "inversion_requires_review", "reciprocal_breakends"}:
        flags.append(structure)
    if kind == "INS" and not size:
        flags.append("insertion_length_unresolved")
    if depth == "discordant":
        flags.append("depth_discordant")
    if conflicting_sources:
        flags.append("depth_sources_conflict")
    if opposite:
        flags.append("opposing_cnv")
    if near_opposite:
        flags.append("opposing_cnv_boundary")
    if kind in {"DEL", "DUP"} and size is not None and size >= MIN_LARGE_CNV and depth != "supports":
        flags.append("large_cnv_needs_depth_support")
    if size is not None and size >= LARGE_EVENT:
        flags.append("very_large_event_review")
    tier = "retain_for_recall" if hard_review else "exploratory" if flags else "high_confidence"
    if context == "not_assessed":
        flags.append("breakpoint_context_not_assessed")
    return (
        chrom, pos, end, ident, kind, size, filters, sample_filter, gt, qual, gq, pr_ref, pr_alt, sr_ref, sr_alt,
        context, structure, ratio, depth, source, depth_qc,
        local, local_evidence, local_qc, external, external_evidence, ",".join(sorted(opposite)), ",".join(sorted(near_opposite)),
        partner[0] if partner else "", partner[1] if partner else "", info.get("MATEID",""), tier, ";".join(flags) or ".",
    )


def score_vcf(vcf, output, *, sample=None, mask_bed=None, depth_tsv=None,
              alignment=None, samtools=None, lengths=None):
    """Write evidence for every input record and return a de-identified count summary."""
    mask = read_mask(mask_bed) if mask_bed is not None else None
    ratios = read_depth(depth_tsv)
    candidates = {}
    ids, cnvs, mates, duplicate_ids, vcf_contigs = set(), set(), {}, set(), set()
    for record in read_vcf(vcf, sample):
        chrom, pos, ident, alt, _, filters, info, fmt, kind, end, size, partner = record
        vcf_contigs.add(chrom)
        if partner:
            vcf_contigs.add(partner[0])
        if not ident or ident == ".":
            continue
        if ident in ids:
            duplicate_ids.add(ident)
        ids.add(ident)
        if kind in {"DEL", "DUP"}:
            cnvs.add(ident)
            if (filters == "PASS"
                    and fmt.get("FT", ".") in {"PASS", "."} and "," not in alt
                    and fmt.get("GT", ".") in {"0/1", "1/0", "1/1", "0|1", "1|0", "1|1"}
                    and end is not None and end > pos):
                candidates[ident] = chrom, pos, end, kind
        if kind == "BND":
            mates[ident] = chrom, breakpoint_span(pos, info.get("CIPOS")), partner, info.get("MATEID")
    if ratios.keys() - cnvs or ratios.keys() & duplicate_ids:
        raise ValueError("Depth TSV requires unique caller IDs for DEL/DUP records in the VCF.")
    if mask and vcf_contigs and not mask.keys() & vcf_contigs:
        raise ValueError("Mask BED and VCF have no matching chromosome names.")

    candidates = {ident: interval for ident, interval in candidates.items() if ident not in duplicate_ids}
    boundary = {}
    opposing = opposing_cnvs(candidates, boundary)
    local_depth, window_rows, depth_run = {}, (), None
    if alignment is not None:
        if samtools is None or lengths is None:
            raise ValueError("Local CNV depth requires samtools and verified alignment contig lengths.")
        targets = {ident: interval for ident, interval in candidates.items()
                   if interval[2] - interval[1] >= MIN_LARGE_CNV}
        local_depth, window_rows, depth_run = measure_cnv_depth(alignment, samtools, lengths, targets, mask)

    tiers, flags, by_type, by_size = Counter(), Counter(), {}, {}
    pass_alt, pass_alt_by_type, pass_alt_by_size = Counter(), {}, {}
    record_count = 0
    output.mkdir(parents=True, exist_ok=True)
    with ExitStack() as stack:
        staged = []
        for name in (EVIDENCE, SUMMARY, DEPTH_WINDOWS):
            handle = stack.enter_context(NamedTemporaryFile(
                mode="w", encoding="utf-8", newline="", dir=output, delete=False,
            ))
            path = Path(handle.name)
            stack.callback(path.unlink, missing_ok=True)
            staged.append((handle, path, output / name))
        evidence, summary, windows = [item[0] for item in staged]
        window_writer = csv.writer(windows, delimiter="\t", lineterminator="\n")
        window_writer.writerow(WINDOW_FIELDS)
        window_writer.writerows(window_rows)
        writer = csv.writer(evidence, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for record in read_vcf(vcf, sample):
            row = assess(record, mates, mask, ratios, local_depth, duplicate_ids, opposing, boundary)
            writer.writerow(row)
            record_count += 1
            kind, size, tier, reasons = row[4], row[5], row[-2], row[-1]
            tiers[tier] += 1
            by_type.setdefault(kind or "unknown", Counter())[tier] += 1
            if size is None:
                size_bin = "unknown"
            elif size >= LARGE_EVENT:
                size_bin = "at_least_10Mb"
            elif size >= MIN_LARGE_CNV:
                size_bin = "100kb_to_10Mb"
            else:
                size_bin = "below_100kb"
            by_size.setdefault(size_bin, Counter())[tier] += 1
            reasons = reasons.split(";")
            if row[6] == "PASS" and "no_called_alt_genotype" not in reasons:
                pass_alt[tier] += 1
                pass_alt_by_type.setdefault(kind or "unknown", Counter())[tier] += 1
                pass_alt_by_size.setdefault(size_bin, Counter())[tier] += 1
            flags.update(reason for reason in reasons if reason != ".")
        result = dict(ruleset=RULESET, records=record_count, tiers=tiers, by_type=by_type,
                      by_size=by_size, pass_alt_tiers=pass_alt, pass_alt_by_type=pass_alt_by_type,
                      pass_alt_by_size=pass_alt_by_size, flags=flags, mask_supplied=mask is not None, depth_records=len(ratios))
        result["local_depth"] = depth_run
        result["external_depth_records"] = len(ratios)
        result["depth_records"] = len(ratios.keys() | {ident for ident, (ratio, _) in local_depth.items() if ratio is not None})
        json.dump(result, summary, indent=2, sort_keys=True)
        summary.write("\n")
        for handle, path, target in staged:
            handle.close()
            path.replace(target)
    return result


def evidence_options(parser):
    parser.add_argument("--mask-bed", type=Path, help="Optional same-build BED of difficult breakpoints.")
    parser.add_argument("--depth-tsv", type=Path, help="Optional per-sample, per-caller-ID normalized CNV depth TSV.")


def confidence_command(parser):
    parser.add_argument("--vcf", required=True, type=Path, help="Genotyped Manta VCF, plain or gzip.")
    parser.add_argument("--vcf-sample", help="Target VCF sample column, required for multisample input.")
    parser.add_argument("--output", required=True, type=Path, help="Directory for technical evidence and summary.")
    evidence_options(parser)


def run_command(args):
    score_vcf(args.vcf, args.output, sample=args.vcf_sample, mask_bed=args.mask_bed, depth_tsv=args.depth_tsv)
    print(args.output / SUMMARY)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    confidence_command(parser)
    try:
        run_command(parser.parse_args())
    except (OSError, ValueError) as exc:
        parser.exit(1, f"PathoSV: {exc}\n")
