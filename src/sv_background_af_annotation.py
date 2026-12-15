"""Annotate SVs with the highest eligible population allele frequency."""

import argparse

import pandas as pd

from sv_overlap import reciprocal_overlap, reference_chromosome

# Get Parameter
parser = argparse.ArgumentParser(description='SV background allele frequence annotation')
parser.add_argument('--spid', type=str, default = "None", metavar = "", help='Sample ID list if sv raw file without columns names. Default is None.')
parser.add_argument('--threshold', type=float, default = 0.8, metavar = "", help='SV overlap threshold to confirm same SV. Default is 0.8.')
parser.add_argument('--rare', type=str, default = "true", metavar = "", help='Deciding whether output rare sv part which background af < 0.01. Default is true.')
parser.add_argument('--background', type=str, required=True, metavar = "", help='Background cohort sv allele frequence set for annotation.')
parser.add_argument('--sv', type=str, required=True, metavar = "", help='SV file which contains CHROM, START, END, SVTYPE at least.')
parser.add_argument('--match-counts', help='Optional TSV of eligible background record counts per SV.')
parser.add_argument('-o', '--output_prefix', type=str, required=True, metavar = "", help='Output file prefix.')
args = parser.parse_args()

threshold = args.threshold
if not 0 <= threshold <= 1:
    parser.error("--threshold must be between 0 and 1.")
spid_list = args.spid
output_prefix = args.output_prefix

def background_frequency(groups, chrom, start, end, sv_type, overlap_threshold):
    reference = groups.get((reference_chromosome(chrom), sv_type))
    if reference is None:
        return 0, 0
    overlap = reciprocal_overlap(reference.START.to_numpy(), reference.END.to_numpy(), start, end)
    eligible = reference.loc[overlap > overlap_threshold, "Background_AF"]
    # The released method takes the maximum AF among all eligible matches.
    return (eligible.max() if len(eligible) else 0), len(eligible)


# Load data
if spid_list == "None":
    sv_file = pd.read_csv(args.sv,sep='\t', low_memory=False)
else:
    sample_list = pd.read_csv(spid_list,sep='\t', names=["spid"]).spid.tolist()
    sv_file = pd.read_csv(args.sv,sep='\t', names=["CHROM","START","END","SVTYPE"] + sample_list, low_memory=False)

background_sv_af = pd.read_table(args.background)
background_groups = dict(iter(background_sv_af.groupby(["CHROM", "SVTYPE"], sort=False)))

# Background af annotation
matches = [
    background_frequency(background_groups, row.CHROM, row.START, row.END, row.SVTYPE, threshold)
    for row in sv_file.itertuples(index=False)
]
sv_file["Background_AF"] = [frequency for frequency, _ in matches]
if args.match_counts:
    counts = sv_file[["CHROM", "START", "END", "SVTYPE"]].copy()
    counts["match_count"] = [count for _, count in matches]
    counts.to_csv(args.match_counts, sep="\t", index=False)
sv_file.to_csv(output_prefix + "_background_af_annotation.txt", sep="\t", index=False, header=True)

# Extract rare sv
if args.rare == "true":
    sv_rare = sv_file.loc[sv_file.Background_AF < 0.01].copy()
    sv_rare.to_csv(output_prefix + "_background_af_annotation_rare.txt", sep="\t", index=False, header=True)
