# PathoSV

**Transcriptome-aware interpretation of structural variants through tissue-specific gene dosage disruption**

Xin Li Lab · Shanghai Institute of Nutrition and Health, Chinese Academy of Sciences

[![Release](https://img.shields.io/badge/release-v0.10.0-blue)](https://github.com/xlilab/PathoSV/releases/tag/v0.10.0)
[![License](https://img.shields.io/badge/code-GPL--3.0-blue)](LICENSE)
[![Article](https://img.shields.io/badge/article-Genome%20Medicine%202026-blue)](https://doi.org/10.1186/s13073-026-01653-7)

## Download PathoSV 0.10.0 · 完整离线包

**[Download the full Linux x86-64 bundle · 348.7 MiB](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-linux-x86_64.tar.gz)**  ·  **[Installer](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/install-0.10.0.sh)**  ·  [SHA-256](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-linux-x86_64.tar.gz.sha256)  ·  [中文安装与验收](INSTALL.md)

The bundle includes the runtime, SV caller, pinned annotations, expression data and synthetic tests. Real samples require your own matching GRCh38 reference. For single-sample germline short-read WGS research only.

下载上方完整运行包和安装脚本，放在同一个新目录，在 Linux x86-64 上执行下方命令。安装和合成测试无需联网。GitHub 的绿色 **Code → Download ZIP** 和 **Source code** 仅提供源码。

```bash
bash install-0.10.0.sh
```

The installer checks the archive digest, initializes a new directory and tests paired FASTQ and BAM input. Look for `PASS PathoSV 0.10.0 installed`. No sudo, Conda or system Python is required.

[Single-archive installation](INSTALL.md#single) · [All release assets](https://github.com/xlilab/PathoSV/releases/tag/v0.10.0) · [Source verification](INSTALL.md#source)

## How PathoSV works

PathoSV estimates the fraction of a gene's tissue-specific transcript output disrupted by a structural variant (SV), using the **Transcript Disruption Ratio (TDR)**. It combines technical evidence, population frequency and recurrence, transcript expression, dosage sensitivity (MoDs), and disease-related evidence to prioritize research candidates for review.

<img width="1100" alt="PathoSV scientific mechanism: the same structural variant can disrupt different fractions of transcript output across tissues" src="docs/assets/pathosv-mechanism.svg" />

*Mechanism and release-workflow schematic. Expression fractions are illustrative, not measured data or pathogenicity probabilities. The original published multi-caller workflow is preserved in [paper-2026](https://github.com/xlilab/PathoSV/tree/paper-2026).*

## Analyze a sample

Omit `--tissue` to scan 55 reference sources. [Research shortlist](REVERSE.md) covers frequency, retrocopy and breakpoint checks. Read `research_screen.tsv` alongside `research_top3.tsv`. Clinical interpretation requires separate evidence.

Use the matching full chr-prefixed GRCh38 FASTA and indexes. Prepare a reference manifest and verify it before analysis. See [reference preparation](INSTALL.md#reference) for the exact procedure.

```bash
cd PathoSV-0.10.0-linux-x86_64
./bin/pathosv doctor --reference /institution/ref/reference.json
./bin/pathosv tissues
./bin/pathosv run --reads S01_R1.fastq.gz S01_R2.fastq.gz --sample S01 \
  --reference /institution/ref/reference.json --tissue Retina --output /results/S01
```

For a matched BAM, use `--bam S02.bam` instead of `--reads`, and choose a new output directory. See the [0.10.0 usage reference](docs/linux-usage.md#run-from-fastq-or-bam).

### Results

Open **PathoSV_clinical_review.html** locally to inspect each candidate, switch to the complete evidence tables or print a review summary. Eligible single-disease-gene deletions show exon tracks, expression-weighted TDR and a searchable comparison across 55 tissues. The event-wide maximum is shown separately from the gene-specific score. Other event types retain their original evidence without a deletion plot. [Report details and limitations](docs/validation.md).

| Output | Purpose |
|---|---|
| `PathoSV_clinical_review.html` | Patient-context research review |
| `PathoSV_report.html` | Technical evidence and research review |
| `research_top3.tsv` | Up to three research leads with or without a specified tissue |
| `research_screen.tsv` | Frequency, breakpoint and retrocopy review |
| `candidate_svs.tsv` | Tissue-specific events (header only in AUTO) |
| `candidate_sv_genes.tsv` | SV–gene pairs and tissue dosage effects (header only in AUTO) |
| `run.json` | Completion, versions, resource provenance and QC |

First verify `status=complete` in run.json. The installed synthetic report is available under `PathoSV-offline-test/from_fastq/PathoSV_clinical_review.html`. A completed run or empty candidate table is not a clinical diagnosis or exclusion.

[Compare AUTO and Retina in the 0.10.0 synthetic example](examples/synthetic-report/README.md) — a compact, field-level preview of an actual synthetic acceptance run, without patient data.

## Documentation and reproducibility

| Goal | Entry |
|---|---|
| Install and troubleshoot | [INSTALL.md](INSTALL.md) |
| Frozen release and checksums | [v0.10.0](https://github.com/xlilab/PathoSV/releases/tag/v0.10.0) |
| Source environment and resources | [SOURCE_SETUP.md](SOURCE_SETUP.md), [verify the exact release](INSTALL.md#source) |
| Method, validation and limitations | [Validation and interpretation](docs/validation.md), [technical reference](docs/linux-usage.md) |
| Original published workflow and data | [Paper reproducibility](docs/paper-workflow.md) |
| Full download and installation tests | [Offline release verification](https://github.com/xlilab/PathoSV/actions/workflows/offline-release.yml) |
| Lightweight source checks | [GitHub Actions](https://github.com/xlilab/PathoSV/actions/workflows/source-checks.yml) (not full release acceptance) |
| Changes and third-party credits | [CHANGELOG.md](CHANGELOG.md), [NOTICE.md](NOTICE.md) |

The source checkout contains the unified CLI, scientific modules, deployment helpers, tests and resource manifests. The current work tree omits large historical research data and runtime resources. For 0.10.0 source verification, use the [maintainer-supplied archive](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-source.tar.gz). GitHub’s automatic v0.10.0 source archives omit `src/background_signal.py`, which the frozen verifier checks before staging resources.

## Citation and support

Xin Li initiated software development; Xin Li and Hong Jiang co-designed and supervised the original study; Xubing Liu and Haoyu Shen developed the algorithm. See the published author contributions.

Liu X, Chen Z, Jiang Q, Shen H, Liu H, Wang Z, Li Z, Wu J, Jiang H, Li X. Tissue-specific gene dosage disruption is a key feature and pathogenic mechanism of structural variants in the human genome. *Genome Medicine* 18, 76 (2026). [DOI: 10.1186/s13073-026-01653-7](https://doi.org/10.1186/s13073-026-01653-7).

Please record the software version, revision and resource profile. [CITATION.cff](CITATION.cff) · [MoDs](https://github.com/xlilab/MoDs) · [original study's web service](https://www.biosino.org/pathosv/) (separate service; not the local 0.10.0 workflow).

Report reproducible software issues without patient data. Contact: lixin@sinh.ac.cn. See [CONTRIBUTING.md](CONTRIBUTING.md) and [SECURITY.md](SECURITY.md).

**Research use only.** Independent clinical performance has not been established. Third-party resources remain subject to their respective terms.
