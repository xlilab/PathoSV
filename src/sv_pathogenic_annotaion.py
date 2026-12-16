"""Annotate the genes and transcripts affected by structural variants."""

import argparse
import logging

import numpy as np
import pandas as pd

from sv_clinvar import clinvar_matches
from sv_overlap import reference_chromosome
from sv_results import normalize_tdr

# Logging Set
logger = logging.getLogger('SV-ANNO')
logger.setLevel(logging.DEBUG)
ch = logging.StreamHandler()
ch.setLevel(logging.DEBUG)
formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
ch.setFormatter(formatter)
logger.addHandler(ch)

# Get Parameter
parser = argparse.ArgumentParser(description='SV transcriptome pathogenic annotation')
parser.add_argument('--gene', type=str, default = "None", metavar = "", help='Gene and phenotype annotation file.')
parser.add_argument('--exon', type=str, default = "None", metavar = "", help='Exon and transcript annotation file.')
parser.add_argument('--gnocchi', type=str, default = "None", metavar = "", help='Gnocchi score file which is a genomic mutational constraint map calculated from gnomAD dataset.')
parser.add_argument('--clinvar', type=str, default = "None", metavar = "", help='Clinvar SV info file.')
parser.add_argument('--tissue', type=str, default = "None", metavar = "", help='Interesting tissue for annotation. If value is None, output file will not contain transcriptom annotation.')
parser.add_argument('--tpm_trans', type=str, default = "None", metavar = "", help='Transcript TPM matrix file. Default is None.')
parser.add_argument('--mods', type=str, default = "None", metavar = "", help='Path to the Map of Dosage sensitivity (MoDs) file. Default is None.')
parser.add_argument('--sv', type=str, required=True, metavar = "", help='SV file which contains CHROM, START, END, SVTYPE at least.')
parser.add_argument('-o', '--output_prefix', type=str, required=True, metavar = "", help='Output file prefix.')
args = parser.parse_args()

# Load Files
if args.gene != "None":
    hg38_gene = pd.read_table(args.gene)
else:
    hg38_gene = pd.read_table("ref_dir/gene_gencodev26_OMIM_GO_info.txt.gz")
if args.exon != "None":
    hg38_exon = pd.read_table(args.exon)
else:
    hg38_exon = pd.read_table("ref_dir/gencode.v26.annotation_exon_info_with_mane.txt.gz")
if args.gnocchi != "None":
    gnocchi_info = pd.read_table(args.gnocchi)[["chrom", "start", "end", "z"]]
else:
    gnocchi_info = pd.read_table("ref_dir/constraint_z_genome_1kb.qc.download.txt.gz")[["chrom", "start", "end", "z"]]
if args.clinvar != "None":
    clinvar_info = pd.read_table(args.clinvar, low_memory=False)
else:
    clinvar_info = pd.read_table("ref_dir/clinvar_20241027_sv_info.txt.gz", low_memory=False)

sv_info = pd.read_table(args.sv, low_memory=False)
sv_info["CHROM"] = sv_info["CHROM"].astype("str")
sv_info["IND"] = sv_info["CHROM"].str.cat([sv_info["START"].astype("str"), sv_info["END"].astype("str"), sv_info["SVTYPE"].astype("str")], sep="-")

output_prefix = args.output_prefix
select_tissue = args.tissue

if select_tissue not in {"None", "AUTO"}:
    if args.tpm_trans != "None":
        transcript_tpm = pd.read_table(args.tpm_trans, usecols=["ENSG", "ENST", select_tissue], low_memory=False)
    else:
        transcript_tpm = pd.read_table("ref_dir/55tissues_p10_v26_transcript_tpm_mean.txt.gz", usecols=["ENSG", "ENST", select_tissue], low_memory=False)

# Group reference records once. Gnocchi intervals are indexed by start within
# each chromosome so queries inspect only bins that could overlap the SV.
genes_by_chrom = dict(iter(hg38_gene.groupby("CHROM", sort=False)))
exon_indices = hg38_exon.groupby("ENSG", sort=False).indices
gnocchi_by_chrom = {}
for chrom, bins in gnocchi_info.groupby("chrom", sort=False):
    bins = bins.sort_values("start")
    gnocchi_by_chrom[chrom] = (
        bins.start.to_numpy(), bins.end.to_numpy(), bins.z.to_numpy(), (bins.end - bins.start).max()
    )
del gnocchi_info
clinvar_by_chrom = dict(iter(clinvar_info.groupby("CHROM", sort=False)))
clinvar_types = {
    "INV": ("Inversion",),
    "DEL": ("Deletion", "copy_number_loss"),
    "DUP": ("Duplication", "copy_number_gain"),
    "INS": ("Insertion",),
}
for types in tuple(clinvar_types.values()):
    clinvar_types.update(dict.fromkeys(types, types))
empty_genes = hg38_gene.iloc[:0]
empty_clinvar = clinvar_info.iloc[:0]
empty_exon_indices = np.empty(0, dtype=int)
clinvar_evidence_by_sv = {}

# Collect transcript-level annotations before adding the tissue expression.
gene_columns = ["MIM", "Phenotypes", "GO_MF", "GO_BP", "GO_CC"]
annotation_columns = [
    "IND", "SYMBOL", "GENE_TYPE", "Consequence", "ENSG", "ENST", "TRANS_TYPE", "MANE",
    "Gnocchi", *gene_columns, "ClinVar_CLNSIG", "ClinVar_CLNDN", "ClinVar_ALLELEID",
]
annotations = []

for variant in sv_info.itertuples(index=False):
    chrom = reference_chromosome(variant.CHROM)
    gene_end = variant.START if variant.SVTYPE == "INS" else variant.END
    exon_end = variant.START if variant.SVTYPE in {"INS", "Insertion"} else variant.END
    chrom_genes = genes_by_chrom.get(chrom, empty_genes)
    # Include touching gene boundaries as in the original annotation.
    overlapping_genes = chrom_genes.loc[
        (chrom_genes.START <= gene_end) & (chrom_genes.END >= variant.START)
    ]

    gnocchi_score = np.nan
    if chrom in gnocchi_by_chrom:
        starts, ends, scores, max_width = gnocchi_by_chrom[chrom]
        left = starts.searchsorted(variant.START - max_width)
        right = starts.searchsorted(variant.END, side="right")
        overlap_scores = scores[left:right][ends[left:right] >= variant.START]
        known_scores = overlap_scores[~np.isnan(overlap_scores)]
        if known_scores.size:
            gnocchi_score = known_scores.max()

    chrom_clinvar = clinvar_by_chrom.get(chrom, empty_clinvar)
    variant_types = clinvar_types.get(variant.SVTYPE)
    if variant_types is None:
        logger.error("Unrecognized SVTYPE: %s", variant.SVTYPE)
        variant_types = ()
    significance, phenotype, allele, match_status, evidence = clinvar_matches(
        chrom_clinvar.loc[chrom_clinvar.SVTYPE.isin(variant_types)], variant.START, variant.END
    )
    clinvar_evidence_by_sv[variant.IND] = (match_status, evidence)
    clinvar_summary = (significance, phenotype, allele)

    if overlapping_genes.empty:
        annotations.append((
            variant.IND, "-", "-", "Overlap intergenic", "-", "-", "-", "-",
            gnocchi_score, *(["-"] * len(gene_columns)), *clinvar_summary,
        ))
        continue

    for gene in overlapping_genes.itertuples(index=False):
        exons = hg38_exon.iloc[exon_indices.get(gene.ENSG, empty_exon_indices)]
        gene_details = tuple(getattr(gene, column) for column in gene_columns)
        if variant.START < gene.START and gene.END < gene_end:
            consequence = "Overlap all gene"
            # Keep exon-order multiplicity in the direct genome-only output.
            transcript_ids = exons.ENST
        else:
            # The GENCODE snapshot supplies exon intervals. For INS, test
            # the breakpoint. Overlap excludes touching exon boundaries.
            overlapping_exons = exons.loc[
                (exons.END > variant.START) & (exons.START < exon_end)
            ]
            if overlapping_exons.empty:
                annotations.append((
                    variant.IND, gene.SYMBOL, gene.GENE_TYPE, "Overlap intron", gene.ENSG,
                    "-", "-", "-", gnocchi_score, *gene_details, *clinvar_summary,
                ))
                continue
            consequence = None
            transcript_ids = overlapping_exons.ENST.unique()

        if not len(transcript_ids):
            continue
        transcript_details = exons.drop_duplicates("ENST").set_index("ENST")[["TRANS_TYPE", "MANE"]]
        if consequence is None:
            transcript_classes = exons.groupby("ENST", sort=False).CLASS.agg(
                lambda classes: ", ".join(classes.unique())
            )
        for transcript_id in transcript_ids:
            transcript_type, mane = transcript_details.loc[transcript_id]
            affected_region = consequence or "Overlap " + transcript_classes[transcript_id]
            annotations.append((
                variant.IND, gene.SYMBOL, gene.GENE_TYPE, affected_region, gene.ENSG,
                transcript_id, transcript_type, mane,
                gnocchi_score, *gene_details, *clinvar_summary,
            ))

result_anno_df = pd.DataFrame(annotations, columns=annotation_columns)
result_anno_df = result_anno_df.astype({"IND": str, "ENST": str, "ENSG": str, "Consequence": str})
result_df = pd.merge(left=sv_info, right=result_anno_df, on="IND")
del result_anno_df
for position, column in enumerate(("ClinVar_match_status", "ClinVar_matches")):
    result_df[column] = result_df.IND.map({
        variant: match[position] for variant, match in clinvar_evidence_by_sv.items()
    })


# add tpm annotation
if select_tissue == "AUTO":
    # No patient tissue. Keep structural evidence, never feed a reference
    # maximum into the single-tissue clinical or legacy TDR tables.
    auto = result_df.copy()
    auto.loc[auto.Consequence.str.contains("exon"), "Consequence"] = "Overlap exon"
    auto = auto.drop(columns=["ENST", "TRANS_TYPE"])
    auto = auto.sort_values("MANE", kind="stable").drop_duplicates(
        ["IND", "Call_ID", "ENSG", "Consequence"]).sort_index()
    for field in ("Sum_truncated_trascript_TPM", "Gene_TPM", "TDR", "TDR_raw",
                  "Top_truncated_trascript_TPM_rank"):
        auto[field] = "-"
    auto.to_csv(output_prefix + "_AUTO_transcriptom_annotation.txt", sep="\t", index=False)
elif select_tissue != "None":
    result_df_tpm = pd.merge(left=result_df, right=transcript_tpm[["ENST", select_tissue]], on="ENST", how="left")

    result_df_tpm.loc[result_df_tpm.Consequence.str.contains("exon"),"Consequence"] = "Overlap exon"
    result_df_tpm_unique = result_df_tpm[sv_info.columns.tolist() + ["SYMBOL", "ENSG", "GENE_TYPE", "Consequence", "Gnocchi","MIM","Phenotypes","GO_MF", "GO_BP", "GO_CC","ClinVar_CLNSIG", "ClinVar_CLNDN", "ClinVar_ALLELEID", "ClinVar_match_status", "ClinVar_matches"]].drop_duplicates()
    result_df_tpm_unique.index = range(len(result_df_tpm_unique))

    result_expression = []
    affected_by_pair = result_df_tpm.groupby(["IND", "ENSG"], sort=False).indices
    expression_by_gene = transcript_tpm.groupby("ENSG", sort=False).indices
    for row in result_df_tpm_unique.itertuples(index=False):
        affected = result_df_tpm.iloc[affected_by_pair[row.IND, row.ENSG]][
            ["ENST", "MANE", select_tissue]
        ].drop_duplicates()
        mane = "MANE"
        if (affected.MANE == "-").all():
            mane = "-"
        elif (affected.MANE == "OTHER").all():
            mane = "OTHER"

        if row.Consequence in {"Overlap intron", "Overlap intergenic"}:
            result_expression.append((mane, "-", "-", "-", "-", "-"))
            continue

        gene_expression = transcript_tpm.iloc[expression_by_gene.get(row.ENSG, empty_exon_indices)]
        affected_tpm = affected[select_tissue].sum()
        total_tpm = gene_expression[select_tissue].sum()
        affected_rank = gene_expression[select_tissue].rank(ascending=False).loc[
            gene_expression.ENST.isin(affected.ENST)
        ].min()

        # Preserve the published display precision. Prioritization uses the
        # ratio computed from the expression sums before display rounding.
        displayed_affected = round(affected_tpm, 3)
        displayed_total = round(total_tpm, 3)
        displayed_tdr = round(displayed_affected / displayed_total, 2) if displayed_total else 0
        raw_tdr = normalize_tdr(affected_tpm / total_tpm) if total_tpm > 0 else "-"
        result_expression.append((
            mane, displayed_affected, displayed_total, displayed_tdr, raw_tdr,
            int(affected_rank) if pd.notna(affected_rank) else "NAN",
        ))

    tpm_percent_df = pd.DataFrame(result_expression, columns=[
        "MANE", "Sum_truncated_trascript_TPM", "Gene_TPM", "TDR", "TDR_raw",
        "Top_truncated_trascript_TPM_rank",
    ])
    result_df_tpm_unique.index = range(len(result_df_tpm_unique))
    result_df_tpm_unique_tpm_percent_df = pd.concat([result_df_tpm_unique, tpm_percent_df], axis=1)
    
    if (args.mods != "None"):
        from tissue_map import resolve
        mods_frame = pd.read_table(args.mods)
        mod_column = resolve(select_tissue,list(mods_frame.columns)[1:])["mods"]
        if not mod_column:
            raise ValueError("No audited MoDs column for " + select_tissue)
        mods_anno = mods_frame[["ENSG", mod_column]]
        mods_anno.columns = ["ENSG", "MODS"]
        result_df_tpm_unique_tpm_percent_mods_df = pd.merge(left=result_df_tpm_unique_tpm_percent_df, right=mods_anno, how="left", on="ENSG")
        result_df_tpm_unique_tpm_percent_mods_df.to_csv(output_prefix + "_" +select_tissue + "_transcriptom_annotation.txt", sep="\t", index=False, header=True)
    else:
        result_df_tpm_unique_tpm_percent_df.to_csv(output_prefix + "_" +select_tissue + "_transcriptom_annotation.txt", sep="\t", index=False, header=True)
else:
    result_df.to_csv(output_prefix + "_genome_annotation.txt", sep="\t", index=False, header=True)
