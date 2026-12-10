# PathoSV

**Tissue-specific gene dosage disruption by structural variants**

Scientific maintenance at the **Xin Li Lab, Shanghai Institute of Nutrition and Health, Chinese Academy of Sciences**.

PathoSV uses the Transcript Disruption Ratio (TDR) to estimate how much of a gene's expression comes from transcripts affected by a structural variant (SV) in a specified tissue. The workflow produces research candidates for review together with underlying read, segregation, and phenotype evidence. The method and clinical cohort analyses are described in Liu et al., *Genome Medicine* (2026). [Original article](https://doi.org/10.1186/s13073-026-01653-7)

## Run from FASTQ or BAM

The evaluation workflow takes either paired-end short-read WGS FASTQs or an existing coordinate-sorted, single-sample WGS BAM against the same GRCh38 reference. It starts SV calling automatically. The source package includes a Linux x86-64 container recipe for one-time provisioning by the receiving technical team.

**Evaluation scope.** The automated intake profile uses Manta 1.6.0 and the PathoSV annotation engine. The paper used additional orthogonal evidence from LUMPY and CNVnator, Paragraph re-genotyping and exclusion of problematic regions. Apply release acceptance separately to each profile. The package currently has a regional synthetic FASTQ/BAM smoke test and a historical annotation regression. Whole-genome benchmarking and independent institutional acceptance are pending. [Paper methods](https://doi.org/10.1186/s13073-026-01653-7)

### Install an offline evaluation bundle

The institution's technical team can use the prebuilt Linux x86-64 bundle from the same PathoSV release record. Extract the archive to its final location, initialize it once, and configure the institution's validated PathoSV annotation directory and GRCh38 reference. A downloaded archive can be checked with its matching SHA-256 file.

```sh
tar -xzf PathoSV-0.9.0-rc.1-linux-x86_64.tar.gz
cd PathoSV-0.9.0-rc.1-linux-x86_64
./bin/pathosv init
export PATHOSV_ANNOTATION_DIR=/institution/pathosv/annotation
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

### Build the OCI evaluation image

Build the evaluation image from the intended Git revision. Record the full image ID alongside the commit.

```sh
revision="$(git rev-parse HEAD 2>/dev/null || cat REVISION)"
docker build --platform linux/amd64 -f deploy/Dockerfile \
  --build-arg PATHOSV_REVISION="$revision" -t pathosv:evaluation .
docker image inspect pathosv:evaluation --format '{{.Id}}'
```

Place an uncompressed UCSC-style GRCh38 FASTA in a dedicated `reference` directory. Mount that directory writable for indexing. Use the same FASTA build for alignment and analysis. If the selected reference ships with a BWA `.alt` file, put it next to the FASTA before preparation.

```sh
docker run --rm --network none --user "$(id -u):$(id -g)" \
  -v "$PWD/reference:/reference" pathosv:evaluation prepare-reference \
  --fasta /reference/GRCh38.fa --output /reference/reference.json
```

### Run one sample

Prepare host directories named `reference`, `input` and `results`. The receiving team can expose the same two commands as its local job templates. Use a non-identifying sample alias and a new output directory per attempt.

**From paired FASTQ**

```sh
docker run --rm --network none --user "$(id -u):$(id -g)" \
  -v "$PWD/reference:/reference:ro" -v "$PWD/input:/input:ro" \
  -v "$PWD/results:/results" pathosv:evaluation run \
  --reads /input/S01_R1.fastq.gz /input/S01_R2.fastq.gz \
  --sample S01 --reference /reference/reference.json \
  --tissue Retina --output /results/S01
```

**From BAM**

```sh
docker run --rm --network none --user "$(id -u):$(id -g)" \
  -v "$PWD/reference:/reference:ro" -v "$PWD/input:/input:ro" \
  -v "$PWD/results:/results" pathosv:evaluation run \
  --bam /input/S02.bam --sample S02 --reference /reference/reference.json \
  --tissue Brain-Cerebellum --output /results/S02
```

Run `docker run --rm --network none pathosv:evaluation tissues` to list the exact supported tissue names. For BAM, supplying the same reference used to align the data remains an input requirement. The workflow verifies chromosome names and lengths and checks any sequence MD5s present in its header. The BAM branch indexes a local link and records alignment QC. The FASTQ branch aligns reads, marks duplicates and generates a coordinate-sorted BAM. This profile covers germline short-read WGS, one sample at a time and primary chromosomes 1–22, X and Y. Run modes for exomes, long reads, CRAM, somatic samples and pedigree analysis require separate workflows or validation.

### Read a run

| File | Use |
|---|---|
| `PathoSV_report.html` | Offline review in a browser. Search by gene, ID or coordinate. Filter by SV type and review group. Open a row to see its candidate genes. |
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

### Verification

Run the annotation and workflow checks from the repository root with the pinned runtime. The smoke test downloads a public GRCh38 chr1 slice, simulates non-patient paired reads, and reruns the resulting BAM through the same interface. It checks both simulated deletion breakpoints and compares both output paths byte for byte.

```sh
python -m unittest discover -s test -p 'test_workflow.py'
PYTHONPATH=. python test/run_workflow_smoke.py
```

Use validated whole-genome inputs to assess call-level sensitivity, precision and review burden before assigning a stable release. Compare supported calls to the benchmark truth by event class and size, and check TDR and candidate rank on authorized examples from the paper's workflow. Review the output with a receiving analyst who completes the run from the handoff document alone.

## Release and support

GitHub is the canonical source, citation and release index. The stable release record should identify the exact Git tag and commit, SHA-256, supported input modes, validated platform, reference and annotation revisions, and a summary of regression, whole-genome and independent deployment checks. A pre-release is suitable for scoped institutional acceptance testing. Request operational support through the receiving team's technical route, and use the public issue tracker for reproducible software defects without sample data.

## Authors and citation

Xin Li initiated the PathoSV software development. Xin Li and Hong Jiang co-designed and supervised the original study. Xubing Liu and Haoyu Shen developed the algorithm. The original article records additional author contributions. For publications, cite the article below and record the exact software revision or release in the Methods. [Author contributions](https://doi.org/10.1186/s13073-026-01653-7)

> Liu X, Chen Z, Jiang Q, Shen H, Liu H, Wang Z, Li Z, Wu J, Jiang H, Li X. Tissue-specific gene dosage disruption is a key feature and pathogenic mechanism of structural variants in the human genome. *Genome Medicine*. 2026;18:76. https://doi.org/10.1186/s13073-026-01653-7

- [PathoSV online SV annotation](https://www.biosino.org/pathosv/)
- [MoDs](https://github.com/xlilab/MoDs)
- [Code, releases and issue reporting](https://github.com/xlilab/PathoSV)
