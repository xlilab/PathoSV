"""Write a versioned, event-level review report and compatible evidence tables."""

import csv
from collections import defaultdict
from html import escape
from pathlib import Path
from string import Template

LARGE_EVENT_BP = 10_000_000
REPORT = "PathoSV_report.html"
EVENTS = "candidate_svs.tsv"
GENES = "candidate_sv_genes.tsv"
REVIEW = "candidate_sv_review.tsv"
MATCH_COUNTS = "details/background_match_counts.tsv"

CONTEXT_FIELDS = ("sample_alias", "assembly", "tissue")
EVENT_FIELDS = (
    *CONTEXT_FIELDS, "sv_id", "caller_id", "chromosome", "start_1based", "end_1based",
    "interval_basis", "sv_type", "sv_length_bp", "review_group", "background_af",
    "background_match_status", "background_match_count", "clinvar_match_status",
    "clinvar_significance", "clinvar_matches_json", "candidate_gene_count", "max_tdr",
    "technical_tier", "technical_flags",
)
REVIEW_EVIDENCE = (
    "depth_source", "depth_evidence", "depth_qc", "local_depth_ratio", "local_depth_evidence",
    "local_depth_qc", "external_depth_ratio", "external_depth_evidence", "opposing_cnv_ids",
    "opposing_cnv_boundary_ids",
)
REVIEW_FIELDS = (*EVENT_FIELDS, "review_priority", *REVIEW_EVIDENCE)
REVIEW_LABELS = {
    "priority_review": "优先复核", "exploratory_review": "探索与待查",
    "evidence_conflict": "技术证据冲突",
}
GENE_FIELDS = (
    *CONTEXT_FIELDS, "sv_id", "ensembl_gene_id", "gene_symbol", "gene_biotype",
    "consequence", "tdr", "affected_transcript_tpm", "gene_tpm", "mane_status",
    "top_affected_transcript_rank", "gnocchi", "mods", "source_row_count",
)

EVENT_TYPES = {"DEL": "缺失", "DUP": "重复", "INV": "倒位", "INS": "插入"}
TECHNICAL_LABELS = {
    "high_confidence": "技术证据较强", "exploratory": "需技术复核", "retain_for_recall": "保留待查",
}
CONSEQUENCES = {"Overlap all gene": "覆盖全基因", "Overlap exon": "重叠外显子"}
CLINVAR_STATUS = {
    "no_match": "无匹配", "single_match": "单条匹配", "multiple_matches": "多条匹配",
    "disagreeing_labels": "标签有分歧",
}
TEMPLATE = Path(__file__).with_name("sv_report.html")


def normalize_tdr(value):
    """Correct floating-point overshoot; preserve substantial anomalies for audit."""
    return 1.0 if 1.0 < value <= 1.0 + 1e-12 else value


def read_rows(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def coordinate_key(row):
    return tuple(row[key] for key in ("CHROM", "START", "END", "SVTYPE"))


def event_order(event):
    chromosome = event["chromosome"].removeprefix("chr")
    contig_order = {"X": 23, "Y": 24}
    contig_rank = int(chromosome) if chromosome.isdecimal() else contig_order.get(chromosome, 25)
    return (
        event["review_group"] == "large_event_review", -event["max_tdr"], contig_rank,
        event["start_1based"], event["end_1based"], event["sv_type"],
    )


def optional_field(row, field):
    value = row.get(field, "")
    return "" if value in {"-", "NAN"} else value


def write_review_outputs(output, annotated, status, counts, *, technical_path=None):
    """Collapse review tables by SV and gene while retaining the source evidence."""
    context = {field: status[field] for field in CONTEXT_FIELDS}
    match_counts = {coordinate_key(row): int(row["match_count"]) for row in read_rows(output / MATCH_COUNTS)}
    source_by_pair = defaultdict(list)
    event_evidence = {}
    for row in read_rows(output / "prioritized_candidates.tsv"):
        source_by_pair[row["IND"], row["ENSG"]].append(row)
        event_evidence.setdefault(row["IND"], row)
    exceptional_pairs = {
        (row["IND"], row["ENSG"]) for row in read_rows(annotated)
        if row["TDR_raw"] not in {"", "-"} and not 0 <= float(row["TDR_raw"]) <= 1
    }

    genes_by_sv = defaultdict(list)
    for (sv_id, gene_id), sources in source_by_pair.items():
        representative = max(sources, key=lambda row: (float(row["TDR_raw"]), row["Consequence"] == "Overlap all gene"))
        genes_by_sv[sv_id].append({
            **context, "sv_id": sv_id, "ensembl_gene_id": gene_id,
            "gene_symbol": optional_field(representative, "SYMBOL"),
            "gene_biotype": optional_field(representative, "GENE_TYPE"),
            "consequence": representative["Consequence"], "tdr": float(representative["TDR_raw"]),
            "affected_transcript_tpm": optional_field(representative, "Sum_truncated_trascript_TPM"),
            "gene_tpm": optional_field(representative, "Gene_TPM"),
            "mane_status": optional_field(representative, "MANE"),
            "top_affected_transcript_rank": optional_field(representative, "Top_truncated_trascript_TPM_rank"),
            "gnocchi": optional_field(representative, "Gnocchi"), "mods": optional_field(representative, "MODS"),
            "source_row_count": len(sources),
        })

    technical_by_call = {}
    if technical_path is not None:
        for evidence in read_rows(technical_path):
            if evidence["filter"] != "PASS" or "no_called_alt_genotype" in evidence["technical_flags"]:
                continue
            pos, end = evidence["pos_1based"], evidence["end_1based"]
            if evidence["sv_type"] == "INS" and evidence["sv_length_bp"]:
                end = str(int(pos) + int(evidence["sv_length_bp"]))
            key = (evidence["chromosome"], pos, end, evidence["sv_type"], evidence["caller_id"])
            technical_by_call.setdefault(key, evidence)

    events, review_by_sv = [], {}
    for sv_id, genes in genes_by_sv.items():
        row = event_evidence[sv_id]
        start, end = int(row["START"]), int(row["END"])
        length = end - start
        match_count = match_counts[coordinate_key(row)]
        evidence = technical_by_call.get((*coordinate_key(row), row.get("Call_ID", "")), {})
        if (evidence.get("depth_evidence") == "discordant" or evidence.get("opposing_cnv_ids")
                or evidence.get("opposing_cnv_boundary_ids")):
            priority = "evidence_conflict"
        elif evidence.get("technical_tier") == "high_confidence" and length < LARGE_EVENT_BP:
            priority = "priority_review"
        else:
            priority = "exploratory_review"
        review_by_sv[sv_id] = {
            "review_priority": priority, **{key: evidence.get(key, "") for key in REVIEW_EVIDENCE},
        }
        genes.sort(key=lambda gene: (-gene["tdr"], gene["gene_symbol"], gene["ensembl_gene_id"]))
        events.append({
            **context, "sv_id": sv_id, "caller_id": optional_field(row, "Call_ID"), "chromosome": row["CHROM"],
            "start_1based": start, "end_1based": end, "sv_type": row["SVTYPE"], "sv_length_bp": length,
            "interval_basis": "insertion_length_proxy" if row["SVTYPE"] == "INS" else "vcf_pos_end",
            "review_group": "large_event_review" if length >= LARGE_EVENT_BP else "standard_review",
            "background_af": row["Background_AF"] if match_count else "",
            "background_match_status": "matched" if match_count else "no_match",
            "background_match_count": match_count, "clinvar_match_status": row["ClinVar_match_status"],
            "clinvar_significance": optional_field(row, "ClinVar_CLNSIG"),
            "clinvar_matches_json": row["ClinVar_matches"],
            "candidate_gene_count": len(genes), "max_tdr": genes[0]["tdr"],
            "technical_tier": evidence.get("technical_tier", ""),
            "technical_flags": evidence.get("technical_flags", ""),
        })
    events.sort(key=event_order)
    review = [{**event, **review_by_sv[event["sv_id"]]} for event in events]
    category_order = {"priority_review": 0, "exploratory_review": 1, "evidence_conflict": 2}
    review.sort(key=lambda event: category_order[event["review_priority"]])
    conflicts = [event for event in review if event["review_priority"] == "evidence_conflict"]
    genes = [gene for event in events for gene in genes_by_sv[event["sv_id"]]]
    large_events = [event for event in events if event["review_group"] == "large_event_review"]
    counts.update(
        tdr_prioritized_svs=len(events), tdr_prioritized_sv_gene_pairs=len(genes),
        tdr_prioritized_source_rows=sum(map(len, source_by_pair.values())),
        large_candidate_svs=len(large_events),
        large_candidate_sv_gene_pairs=sum(event["candidate_gene_count"] for event in large_events),
        tdr_out_of_range_sv_gene_pairs=len(exceptional_pairs),
        conflict_candidate_svs=len(conflicts),
        conflict_candidate_sv_gene_pairs=sum(event["candidate_gene_count"] for event in conflicts),
    )
    write_tsv(output / EVENTS, EVENT_FIELDS, events)
    write_tsv(output / GENES, GENE_FIELDS, genes)
    write_tsv(output / REVIEW, REVIEW_FIELDS, review)
    report = render_report(status, counts, review, genes_by_sv)
    (output / REPORT).write_text(report, encoding="utf-8")
    return counts


def html_value(value):
    return escape(str(value)) if value != "" else "—"


def length_label(length):
    if length >= 1_000_000:
        return f"{length / 1_000_000:.2f} Mb"
    if length >= 1_000:
        return f"{length / 1_000:.2f} kb"
    return f"{length:,} bp"


def render_gene_rows(genes, tissue):
    rows = []
    for gene in genes:
        cells = [
            html_value(gene["gene_symbol"]), html_value(gene["ensembl_gene_id"]),
            html_value(CONSEQUENCES.get(gene["consequence"], gene["consequence"])),
            f'{gene["tdr"]:.2%}', html_value(gene["gene_tpm"]),
            html_value(gene["mane_status"]), html_value(gene["gnocchi"]), html_value(gene["mods"]),
        ]
        rows.append("<tr>" + "".join(f"<td>{cell}</td>" for cell in cells) + "</tr>")
    return (
        '<div class="gene-scroll"><table class="genes" aria-label="候选基因">'
        '<thead><tr><th>基因</th><th>Ensembl ID</th><th>影响</th><th>TDR</th>'
        f'<th>{html_value(tissue)} TPM</th><th>MANE</th><th>Gnocchi</th><th>MoDs</th></tr>'
        "</thead><tbody>" + "".join(rows) + "</tbody></table></div>"
    )


def render_event(event, genes, tissue, index):
    chrom = event["chromosome"]
    start, end = event["start_1based"], event["end_1based"]
    kind = event["sv_type"]
    size = event["sv_length_bp"]
    group = event["review_group"]
    omits_interval = kind == "INS"
    locus = f"{chrom}:{start:,}" if omits_interval else f"{chrom}:{start:,}–{end:,}"
    symbols = " ".join(gene["gene_symbol"] for gene in genes)
    terms = html_value(f'{event["sv_id"]} {event["caller_id"]} {locus} {symbols} ' +
                       " ".join(gene["ensembl_gene_id"] for gene in genes)).casefold()
    large_badge = '<span class="flag">大跨度</span>' if group == "large_event_review" else ""
    af = f'{float(event["background_af"]) * 100:.4g}%' if event["background_match_count"] else "无匹配"
    af_detail = f'{event["background_match_count"]} 条背景记录'
    clinvar = CLINVAR_STATUS.get(event["clinvar_match_status"], event["clinvar_match_status"])
    if event["clinvar_significance"] and event["clinvar_match_status"] != "disagreeing_labels":
        clinvar += f' · {event["clinvar_significance"]}'
    name = html_value(locus)
    event_size = length_label(size)
    tier = TECHNICAL_LABELS.get(event.get("technical_tier"), "")
    flags = html_value(event.get("technical_flags", ""))
    priority = event["review_priority"]
    priority_label = html_value(REVIEW_LABELS[priority])
    local = html_value(event["local_depth_ratio"])
    external = html_value(event["external_depth_ratio"])
    opposing = html_value(event["opposing_cnv_ids"])
    boundary = html_value(event["opposing_cnv_boundary_ids"])
    depth_qc = html_value(event["depth_qc"])
    return f'''<tbody class="event" data-group="{group}" data-priority="{priority}" data-type="{kind}" data-search="{terms}">
<tr>
<td><button class="expand" type="button" aria-expanded="false" aria-controls="detail-{index}">{name}<span aria-hidden="true">⌄</span></button></td>
<td><span class="type">{kind}</span> {EVENT_TYPES[kind]}</td>
<td class="number" title="{size:,} bp">{event_size} {large_badge}</td>
<td title="{af_detail}">{af}</td><td>{event["max_tdr"]:.2%}</td>
<td>{event["candidate_gene_count"]:,}</td><td>{html_value(clinvar)}</td><td title="{flags}">{html_value(tier)}<br>{priority_label}</td>
</tr>
<tr id="detail-{index}" class="detail" hidden><td colspan="8">
<div class="detail-meta"><span>调用器记录 <code>{html_value(event["caller_id"])}</code></span>
<span>背景记录 {event["background_match_count"]:,} 条</span><span>技术证据标记 <code>{flags}</code></span></div>
<div class="detail-meta"><span>局部 BAM 深度比 {local}</span><span>外部深度比 {external}</span>
<span>深度质控 <code>{depth_qc}</code></span><span>同区间反向事件 <code>{opposing}</code></span>
<span>近同区间反向事件 <code>{boundary}</code></span></div>
<template>{render_gene_rows(genes, tissue)}</template>
</td></tr>
</tbody>'''


def render_report(status, counts, events, genes_by_sv):
    rows = "\n".join(render_event(event, genes_by_sv[event["sv_id"]], status["tissue"], index)
                     for index, event in enumerate(events, 1))
    large = counts["large_candidate_svs"]
    large_note = ""
    if large:
        large_note = (
            f'<p class="review-note"><strong>大跨度复核</strong>　{large:,} 个候选 SV 的跨度至少 10 Mb，'
            f'对应 {counts["large_candidate_sv_gene_pairs"]:,} 个 SV–基因对。可用复核分组筛选。</p>'
        )
    if counts["conflict_candidate_svs"]:
        large_note += (
            f'<p class="review-note"><strong>技术证据冲突</strong>　{counts["conflict_candidate_svs"]:,} 个候选，'
            f'涉及 {counts["conflict_candidate_sv_gene_pairs"]:,} 个 SV–基因对。可按技术复核分流筛选。</p>'
        )
    anomalies = counts["tdr_out_of_range_sv_gene_pairs"]
    if anomalies:
        large_note += f'<p class="review-note">另有 {anomalies:,} 个 SV–基因对的 TDR 超出范围，已标记于运行统计。</p>'
    empty_text = "没有达到本次筛选条件的候选 SV。"
    template = Template(TEMPLATE.read_text(encoding="utf-8"))
    return template.substitute(
        sample=html_value(status["sample_alias"]), assembly=html_value(status["assembly"]),
        tissue=html_value(status["tissue"]), version=html_value(status["release"]),
        revision=html_value(status["source_revision"]), initiator=html_value(status["development_initiator"]),
        maintainer=html_value(status["maintainer"]), repository=html_value(status["repository"]),
        paper=html_value(status["paper"]), input_type=html_value(status["input_type"]),
        eligible=f'{counts["eligible"]:,}', rare=f'{counts["rare"]:,}',
        event_count=f'{counts["tdr_prioritized_svs"]:,}', gene_pairs=f'{counts["tdr_prioritized_sv_gene_pairs"]:,}',
        event_rows=rows, large_note=large_note, empty_text=empty_text,
        empty_hidden="hidden" if events else "", table_hidden="" if events else "hidden",
    )
