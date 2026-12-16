# PathoSV 0.10.0


Omit --tissue to explore expression across 55 reference tissues. Read [REVERSE.md](REVERSE.md) for thresholds and limits.
**Research distribution · Linux x86-64 · GRCh38 · 16 December 2026**

[中文部署与验收](../INSTALL.md) · [Citation](../CITATION.cff) · [Data and software credits](../NOTICE.md)

For research use only. Independent clinical performance has not been established. An empty table does not rule out disease.

**Tissue-specific gene dosage disruption by structural variants**

Scientific maintenance at the **Xin Li Lab, Shanghai Institute of Nutrition and Health, Chinese Academy of Sciences**.

PathoSV uses the Transcript Disruption Ratio (TDR) to estimate how much of a gene's expression comes from transcripts affected by a structural variant (SV) in a specified tissue. The workflow produces research candidates for review together with underlying read, segregation, and phenotype evidence. The method and clinical cohort analyses are described in Liu et al., *Genome Medicine* (2026). [Original article](https://doi.org/10.1186/s13073-026-01653-7)

## Run from FASTQ or BAM

The research workflow takes either paired-end short-read WGS FASTQs or an existing coordinate-sorted, single-sample WGS BAM against the same GRCh38 reference. It starts SV calling automatically. The offline Linux x86-64 package includes the runtime and annotation references.

**Evaluation scope.** The automated intake profile uses Manta 1.6.0 and the PathoSV annotation engine. The paper used additional orthogonal evidence from LUMPY and CNVnator, Paragraph re-genotyping and exclusion of problematic regions. Apply release acceptance separately to each profile. The package currently has a regional synthetic FASTQ/BAM smoke test and a historical annotation regression. Whole-genome benchmarking and independent institutional acceptance are pending. [Paper methods](https://doi.org/10.1186/s13073-026-01653-7)

### Install the offline research bundle

The institution's technical team can use the prebuilt Linux x86-64 bundle distributed by the Xin Li Lab. Extract the archive to its final location, initialize it once, and configure the institution's validated PathoSV annotation directory and GRCh38 reference. A downloaded archive can be checked with its matching SHA-256 file.

```sh
sha256sum -c PathoSV-0.10.0-linux-x86_64.tar.gz.sha256
tar -xzf PathoSV-0.10.0-linux-x86_64.tar.gz
cd PathoSV-0.10.0-linux-x86_64
env -i PATH=/usr/bin:/bin LANG=C ./bin/self-test
export PATHOSV_ANNOTATION_DIR="$PWD/app/ref_dir"
./bin/pathosv doctor
./bin/pathosv prepare-reference --fasta /institution/ref/GRCh38.fa \
  --output /institution/ref/reference.json
./bin/pathosv doctor --reference /institution/ref/reference.json
```

Prepare the uncompressed chr-prefixed GRCh38 FASTA and its indexes together with `reference.json`. Use the exact FASTA that was used to align an existing BAM. `--fasta` takes the sequence file during preparation. `--reference` takes the generated JSON during analysis. `PATHOSV_ANNOTATION_DIR` points to the seven separate annotation files listed in the release checksum file, including the population AF and tissue expression references. Both the portable runtime doctor and each analysis verify the seven files against `annotation_files.sha256` and validate their headers.

Use `doctor --reference` to verify the prepared alignment reference before opening a task to analysts. When the institution already has trusted indexes for the same FASTA, add `--reuse-indices` to reference preparation. For BAM-only installations, add `--bam-only` to both `prepare-reference` and `doctor --reference` to skip BWA indexes while verifying the FASTA and its `.fai`. A writable reference staging directory may use symbolic links to the institution's source FASTA and indexes.

The packed runtime is initialized for one location. Extract a fresh copy when relocating or upgrading it.

For a provisioned native environment, the two sample commands become:

```sh
./bin/pathosv run --reads S01_R1.fastq.gz S01_R2.fastq.gz --sample S01 \
  --reference /institution/ref/reference.json --tissue Retina --output /results/S01
./bin/pathosv run --bam S02.bam --sample S02 \
  --reference /institution/ref/reference.json --tissue Brain-Cerebellum --output /results/S02
```

Use `./bin/pathosv tissues` to check exact tissue names. Read the BAM reference identity status in run.json. A sequence dictionary without MD5 values cannot establish full reference identity.

### Read a run

| File | Use |
|---|---|
| `PathoSV_clinical_review.html` | Primary patient-context review. Open the technical report for research and raw evidence. |
| `PathoSV_report.html` | Technical review in a browser. Search by gene, ID or coordinate. Filter by SV type and review group. Open a row to see its candidate genes. |
| `candidate_svs.tsv` | One row per candidate SV, including length, background match status, ClinVar evidence and number of candidate genes. |
| `candidate_sv_genes.tsv` | One row per candidate SV and Ensembl gene, including TDR, gene expression and number of contributing annotation rows. |
| `PathoSV_summary.txt` | Run summary with counts, the maintainer and citation. |
| `run.json` | Completion status, stage, checksums, tool versions, source revision, counts and output schema version. |
| `alignment_qc.json` | Alignment counts and pairing metrics |
| `manta/results/variants/diploidSV.vcf.gz` | Primary germline caller output |
| `manta_diploid_inversions.vcf` and `eligible_sv.tsv` | Converted inversion representation and records entering annotation |
| `pathosv_background_af_annotation.txt` | All eligible records with background allele frequency |
| `pathosv_<tissue>_transcriptom_annotation.txt` | Rare SV annotations, TDR and MoDs if the tissue is available in both references |
| `prioritized_candidates.tsv` | Compatible per-annotation output with `TDR_raw > 0.25`, ordered by decreasing `TDR_raw`. Multiple annotation rows can reference the same SV–gene pair. |
| `details/background_match_counts.tsv` | Background records meeting the reciprocal-overlap rule per eligible SV. |
| `workflow.log` | Local troubleshooting by the receiving technical team |

Use `status=complete` in `run.json` to accept the technical result. A completed run can legitimately produce an empty candidate table. PathoSV uses the highest AF among same-type background records with reciprocal overlap greater than 80%. It reports zero when no record meets the overlap rule. The TDR implementation uses the exon intervals supplied by the GENCODE v26 snapshot. `TDR` retains the historical display precision, and `TDR_raw` uses the expression sums before rounding. `ClinVar_matches` records the allele IDs, significance labels, phenotypes and reciprocal overlap. `ClinVar_match_status` flags differing labels among these matches. The run summary reports whether every BAM contig was validated by MD5 or whether the check relied on contig names, lengths and available MD5s. For external troubleshooting, first send the error text and release revision. Keep sequence files and raw run logs in the institutional environment.

Review tables use UTF-8 and stable English column names. `background_af`, `max_tdr` and `tdr` are fractions. Numeric fields are blank when unavailable. `background_match_count` distinguishes an AF of zero with no qualifying match from an AF of zero reported by a matching reference record. Coordinates follow VCF POS and END for interval events; for insertions, the event table gives POS and an endpoint derived from the insertion length, marked `insertion_length_proxy`. Events of at least 10 Mb are flagged for review in the browser and event table. Review counts use unique SV identifiers and SV–Ensembl-gene pairs. Substantial out-of-range TDR values are retained in the full annotation and counted separately in `run.json`.

If `run.json` reports a reference or BAM dictionary mismatch, retrieve the original FASTA used to align that BAM and prepare a matching manifest. If annotation files are missing, use the filenames reported in the error to check the release checksum list and `PATHOSV_ANNOTATION_DIR`.

## Research method and published calling workflow

The published workflow generated candidate events with Manta 1.6.0 and converted paired inversion breakends. It removed problematic regions and used additional methods according to SV type and size.

- Below 200 bp, Paragraph was used for re-genotyping.
- For deletions and duplications from 200 bp to less than 100 kb, LUMPY or CNVnator provided supporting evidence at greater than 80% reciprocal overlap.
- For deletions and duplications at least 100 kb, CNVnator provided the required support.
- At least 200 bp, inversions and insertions followed the paper's type-specific handling.

The historical research scripts `scripts/filter_manta_sv_pipeline.sh` and `scripts/manta_qc.py` document this part of the workflow. The shell script expects project-specific paths and previous caller outputs. To reproduce the original cohort analysis, use the versions, allowed regions, reference inputs and parameters described in the paper and its supplement. [Paper methods and supplement](https://doi.org/10.1186/s13073-026-01653-7)

### Annotate an existing SV table

The research annotation scripts accept a tab-delimited table with `CHROM`, `START`, `END` and `SVTYPE`. The overlap threshold and the rare-variant cutoff govern different steps. The default background match uses overlap greater than 0.8. Rare candidates use background AF below 0.01.

```sh
python src/sv_background_af_annotation.py \
  --background ref_dir/1KG_china_gtex_manta_qc_jasmine_merge0.8_max_af.txt.gz \
  --sv calls.tsv --threshold 0.8 -o analysis
python src/sv_pathogenic_annotaion.py \
  --sv analysis_background_af_annotation_rare.txt --tissue Retina -o analysis
```

Run these commands from the repository root with the pinned Python environment. For an insertion, the workflow's AF interval uses the VCF POS and POS plus inserted length. TDR uses the insertion breakpoint. Other supported events use POS and END. Keep the raw caller VCF for coordinate review.

### Verification and support

For the offline distribution, run `./bin/self-test` in a newly extracted copy. This runs technical checks and compares synthetic paired FASTQ and BAM results. It does not require patient data or a full reference genome. For a source checkout see SOURCE_SETUP.md in the distribution branch. The published research workflow and data remain available on the main branch. Report reproducible defects via GitHub without sending patient records or raw results.

## Authors and citation

Xin Li initiated the PathoSV software development. Xin Li and Hong Jiang co-designed and supervised the original study. Xubing Liu and Haoyu Shen developed the algorithm. The original article records additional author contributions. For publications, cite the article below and record the exact software revision or release in the Methods. [Author contributions](https://doi.org/10.1186/s13073-026-01653-7)

> Liu X, Chen Z, Jiang Q, Shen H, Liu H, Wang Z, Li Z, Wu J, Jiang H, Li X. Tissue-specific gene dosage disruption is a key feature and pathogenic mechanism of structural variants in the human genome. *Genome Medicine*. 2026;18:76. https://doi.org/10.1186/s13073-026-01653-7

- [PathoSV online SV annotation](https://www.biosino.org/pathosv/)
- [MoDs](https://github.com/xlilab/MoDs)
- [Code, releases and issue reporting](https://github.com/xlilab/PathoSV)

### Technical confidence for Manta calls

`pathosv run` records technical confidence for every post-inversion-conversion
Manta VCF record. Candidate SVs carry the tier and flags in the review HTML and
in the two appended columns of `candidate_svs.tsv`.
Candidate inclusion, gene pairs, and TDR ordering follow the existing workflow.
For an existing Manta VCF, run the technical stage directly:

```bash
pathosv sv-confidence --vcf diploidSV.vcf.gz --output sample_sv_qc
```

The command needs no annotation reference, BAM, or second caller. For a joint
VCF, specify `--vcf-sample`. Use the original germline VCF if caller-filtered
records are needed. A PASS-only input yields a PASS-only audit. Summaries count
**VCF records**, so two reciprocal BND rows are two records. BND pairing checks
the reciprocal identifiers, both coordinates (allowing the declared CIPOS
interval), and bracket orientation.
Standalone scoring keeps the original VCF representation. To compare INV tiers
with a full run, pass the same inversion-normalized VCF to both.

- `high_confidence` requires caller PASS, no failing sample FT, an alternate GT, QUAL and sample GQ
  both at least 20, at least three alternate paired-read counts and three
  alternate split-read counts, and no technical review trigger. Treat PR and
  SR as separate signal types because a fragment can contribute to both.
- `exploratory` includes single-signal or lower-quality calls, imprecise
  breakpoints, inversions lacking both orientation tags, reciprocal breakends,
  affected mask positions, CNVs of at least 100 kb without supportive depth,
  and all events spanning at least 10 Mb.
- `retain_for_recall` includes caller-filtered records, missing alternate GT
  or no observed alternate read support, unsupported variants or malformed
  or invalid intervals. Conflicting depth or opposite-copy calls trigger a
  separate evidence-conflict review queue.

The FASTQ/BAM workflow uses the indexed sample alignment and bundled samtools.
Large autosomal DEL/DUP use sparse 2 kb windows. Targeted 200 bp to <100 kb
events also receive adaptive depth analysis. Read depth is a review signal,
with GC calibration where sufficient matched controls are available.
Q0 includes aligned bases from MAPQ 255. Q20 accepts only MAPQ 20 through
254 because 255 denotes unavailable mapping quality. Both use the same
flag exclusions and M, =, X bases. Supplied ratios never replace missing
paired depth and breakpoint evidence for a novel core deletion.

Optional `--mask-bed` uses 0-based half-open coordinates and the same assembly
and contig names. The breakpoint_context field refers only to supplied
intervals and automatic reference gaps in a prepared reference. A clear
result is scoped to those intervals. See locus_review.tsv for the separate
versioned difficult-region analysis in the integrated workflow. The
standalone sv-confidence command only evaluates its own supplied mask.
`--depth-tsv` accepts unique `caller_id` and
`normalized_depth_ratio` columns from the same sample, where 1 is the
expected copy-neutral depth for the locus. Supply only ratios from a
depth procedure with appropriate ploidy, coverage, and repeat handling.
For deletions, ratios at or below 0.75 support the call and ratios at or above
0.9 are discordant. For duplications, the corresponding bounds are at or
above 1.25 and at or below 1.1. Other ratios are inconclusive. Missing
per-call depth remains unassessed in VCF-only mode. In the normal workflow,
external and local depth are retained side by side. When one supports and the
other contradicts the event, it appears in the conflict queue. PASS DEL/DUP
of opposite direction with at least 80% reciprocal overlap also enter that
queue. The separate `candidate_sv_review.tsv` and HTML review filter retain
all candidates and expose their supporting or conflicting evidence.
`sv_depth_windows.tsv` records the genomic windows, mean depth and per-event QC.

`sv_technical_evidence.tsv` includes the input support values and review flags.
`sv_technical_summary.json` records the ruleset and counts overall, by
size and by SV type, with a separate breakdown for PASS records carrying an
alternate genotype. These v1 thresholds are review heuristics. Technical tiers
have no clinical classification or calibrated probability of call correctness.

### Patient-context review

The primary report is `PathoSV_clinical_review.html`. The original technical
report is `PathoSV_report.html`. `clinical_sv_review.tsv` records four review
tiers, their reasons, and variant verification prompts. C1 and C2 are visible
on the primary page. C1 is split into C1a and C1b. C3 and C4 appear in the expandable appendix. The existing
AF, TDR, candidate tables and their ordering are unchanged.

Optionally pass `--clinical-context case.json`. Use a non-identifying case
context and a laboratory-reviewed panel. The fields below use a fictional
gene, disease and variant. The coordinates use PathoSV's GRCh38 VCF POS/END
convention, including its insertion-length proxy for INS.

```json
{
  "assembly": "GRCh38",
  "version": "local-panel-2026-12",
  "disease": "Example disease",
  "hpo": ["HP:0001251"],
  "inheritance": "AD",
  "sample_qc": "pass",
  "panel": [
    {
      "gene": "EXAMPLE",
      "disease": "Example disease",
      "hpo": ["HP:0001251"],
      "mechanism": "HI",
      "inheritance": "AD",
      "source": "Local reviewed panel, record 1"
    }
  ],
  "reviewed_variants": [
    {
      "chromosome": "chr1",
      "start_1based": 100001,
      "end_1based": 250001,
      "sv_type": "DEL",
      "gene": "EXAMPLE",
      "disease": "Example disease",
      "review": "expert_panel",
      "source": "Local reviewed variant database, record 1"
    }
  ]
}
```

Supported panel mechanism labels are HI, TS, other and unknown. Supported
inheritance labels are AD, AR, XL and unknown. The expected QC values are pass,
fail and not_assessed. The laboratory sets this field. Alignment QC is
reported separately. Reviewed-variant provenance must be expert_panel or
laboratory_confirmed. It identifies evidence for the variant and is distinct
from confirmation in the current sample. C1a requires an exact reviewed variant and a disease match. C1b can retain a
candidate without an exact reviewed variant when the supplied gene–disease
evidence is strong or definitive, its own TDR is informative, and read depth
supports a compatible whole-gene dosage mechanism. Both priority tiers require
laboratory QC pass, an assessed unmasked breakpoint context, a compatible
autosomal genotype, and no detected conflict. Matched population AF of at
least 1% blocks priority pending review of ancestry and frequency quality.
The protection branch retains such calls. An autosomal recessive allele with disease and functional evidence remains
in C2. The report records whether a second allele or phase was supplied.
In a case context, `allelic_evidence` optionally links `caller_id`, `gene`,
`disease`, `phase` (in_trans, in_cis, unknown), `source`, `second_allele_id`
and `second_allele_review` (P_LP or candidate). Reviewers supply this evidence.
An in-trans P/LP counterpart can support C1a when the remaining gates pass.
Novel whole-gene deletions of 200 bp to <100 kb require the joint evidence requirements for C1b. Partial exonic losses and breakpoint-dependent
rearrangements receive explicit mechanism review in C2. Large dosage changes
can enter C2 if depth and the disease mechanism support them. Limited evidence and justified conflicting calls
can still warrant C2. HPO matching uses exact supplied identifiers. The bundled ClinVar
snapshot has no review-star field and cannot by itself trigger C1.

Sites with alternate-genotype records and a qualifying ClinVar, panel or
reviewed-variant clue are collected before AF/TDR screening. Protected
eligible sites receive independent functional annotation when needed. A site
with low or absent TDR, common background AF or conflicting technical evidence
can therefore remain available for review. The report shows TDR and MoDs for
each disease-matched gene, and the TSV keeps the separate event-level maximum.
Schema 7 preserves population match counts and evidence status. Near-opposite DEL/DUP at
70–<80% reciprocal overlap receive a review warning. The 80% tier remains a
distinct structural conflict.

C1–C4 express review actions. Variant classification, family segregation and
sample confirmation remain decisions for the laboratory. Reports without
patient context or without a primary finding preserve the limits of the
analysis. Full genotype/phase inference, HPO ontology scoring and clinical
quality calibration are outside this release.


An optional offline knowledge file can be supplied with `--clinical-knowledge`.
It uses the same panel and reviewed-variant entry schema and requires
`assembly: GRCh38`, `version`, `source` and `license`. Optional panel fields
are `disease_aliases` (exact aliases or identifiers), and
`gene_disease_evidence` (definitive, strong, moderate, unspecified). The package
hash and provenance appear in the run record. Only disease- or HPO-matched
knowledge panel entries enter the protection lookup for a case. The
institution's explicit case panel and reviewed evidence can supplement it.

## Coding and splice review (schema 12, GRCh38)

The review tables use the bundled GENCODE v26 CDS and intronic splice intervals (two bases on each side of each intron in protein-coding transcripts). MANE Select and MANE Clinical labels come from the existing exon snapshot. Coordinates use [POS, END) with the VCF anchor excluded. INS uses the site and INV uses the two boundaries. These hits do not establish transcript loss, splice disruption, insertion orientation or phase. The tissue rank records the best affected transcript per gene and may refer to a different transcript than the MANE hit. Missing models and genes outside the supplied functional annotations require separate review.

* core_del_review.tsv selects 200 bp to <100 kb deletions overlapping protein-coding exons, whole genes or splice windows. It keeps held records labelled for follow-up. Its rows are also present in coding_review.tsv. Do not sum these tables.
* coding_review.tsv also tracks duplications, short events, protected sites and junctions. Clinical calls outside the eligible audit, including breakends, remain in the existing clinical tables. Confirm duplications by orientation and insertion site. For X and Y, review GRCh38 PAR boundaries and patient ploidy separately. A single heterozygous deletion calls for checking the second allele and phase where relevant. No SNV search or automatic phasing is performed.
* Priority reflects existing clinical routing and evidence availability. Read support requires PR and SR each at least three using the existing technical rule. They are correlated signals. GC-normalized Q20 control windows of the corresponding width provide empirical 2.5th and 97.5th percentiles and MAD when at least 60 observations are available. These are background descriptors, not confidence intervals for a call or a diagnostic probability. The concordant label requires a simple autosomal event with strong dual-depth support, compatible GT, adequate junction evidence and a directional departure from background. Missing background, limited depth and overlapping events receive separate review labels. AF remains unresolved without appropriate support. The model has no per-locus background callable denominator.
* No clinical tier, frequency, original call or integrated gate is changed by these review tables. Values in technical support columns do not override holds, patient QC or clinical routing. No clinical performance claim follows from retrospective concordance.

## Locus-level review

locus_review.tsv links chromosome, positions, type and caller ID to sample-level evidence. Breakpoint proximity is evaluated on the two adjacent bases using the GIAB v3.3 GRCh38 stratifications. Segmental duplications, low mappability, padded tandem repeats and homopolymers, other difficult intervals and the GIAB union are shown separately from reference gaps. difficult_fraction is overlap with the GIAB union only. The packaged UCSC hg38 gap track is also used for baseline sampling. Hard regions may still contain true events. The per-locus callable background denominator is unknown. See app/src/giab33.json for track paths and file digests. Source files are available from https://giab.s3.amazonaws.com/release/genome-stratifications/v3.3/GRCh38@all/ .

The non-PAR model samples up to 96 autosomal, 80 X and 48 Y windows of 500 bp. A label is issued only for adequate coverage, stable windows and matching relative depth ranges. The label is a coverage proxy and cannot establish sex, karyotype, mosaicism or phase. PAR, boundaries and inconsistent models remain separate. Non-PAR Q0/Q20 ratios are descriptive only. The table column baseline_CN is the regional background expectation before any event, not a called genotype.

Novel core DEL C1b review requires original disease, mechanism and QC checks plus PR and SR support, a compatible genotype, strong dual depth, directional departure from the calibrated background, reference gap assessment, no difficult breakpoint and a low-frequency match. Incomplete evidence stays pending and conflicting novel events receive separate review. A covered locus does not establish population rarity. Keep known, partial and clinically relevant events available for review. This release is for evaluation and lacks independent clinical validation.

## Background evidence and scope

The seven original PathoSV references include the published multi-cohort population AF table. An unmatched record is unresolved. The historical annotation files encode unmatched AF as a numeric placeholder of zero for compatibility. Check details/background_match_counts.tsv and use background_match_status in candidate_svs.tsv. The number of eligible calls is not a count of confirmed rare variants.

A separate aggregate index tracks PASS Manta DEL and DUP calls in 196 samples from the 1000 Genomes Project. Each sample is counted at most once per query using precomputed corrections for overlapping intervals. At least two samples with the same type and at least 90% reciprocal overlap trigger review. Two pilot regions carry a review-only flag based on recurring 1KG alignment signals. Sites have no locus-specific callable denominator. Raw recurrence alone establishes neither population frequency nor artifact status.

The distribution has no GTEx raw-call index, carrier bitmaps or private evidence database. Blank raw_gtex fields mean unassessed. A site already authorized to use the matching extended aggregate snapshot may set PATHOSV_RECURRENCE_DB to its local file. The software checks its digest and stops on mismatch. The extended profile also triggers review at nine of 831 GTEx samples. Record the cohort profile in run.json before comparing runs. With only 1KG available, group-only duplications shorter than 200 bp with unresolved topology, missing frequency and depth evidence and no specific evidence are held for recheck.

The automated caller is Manta 1.6.0. Consult the original study for additional methods used in the publication. The ClinVar snapshot is dated October 2024. Review current evidence and conflicting interpretations before follow-up. Clinical sensitivity, specificity and diagnostic yield are unknown.

### Review report in 0.10.0

Open PathoSV_clinical_review.html in a local browser. Use the top links for
individual candidates or the complete original evidence and appendices.
Printing outputs the review summary only. Keep the full output directory
for the linked technical files. All report graphics work offline.

Single disease-gene deletions with concordant transcript annotations and
reproduced target-tissue TDR can show exon tracks and a 55-tissue expression
comparison. The low-expression cue (gene TPM below 1) is descriptive only.
Other event types retain the original evidence without a deletion plot.
The event-wide maximum is not a substitute for the disease-gene TDR.
In run.json, report_visuals contains primary (main-table rows), verified
(successful plot checks), and unverified (attempted checks without a plot).
