# Synthetic acceptance example · PathoSV 0.10.0

The [complete Linux bundle](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-linux-x86_64.tar.gz) includes a small regional reference and synthetic reads. [Install and run the self-test](../../INSTALL.md) to generate the reports below. No patient data or full GRCh38 download is needed for this example.

## What to look for

Open `PathoSV-offline-test/auto_fastq/PathoSV_clinical_review.html` inside the default installation. Look for **科研探索 Top 3** and compare the first research lead with the specified-tissue run in `from_fastq/`. In this fixture both modes produce **one research lead and zero primary clinical entries**. The same synthetic event is evaluated against different reference expression profiles.

| Input | Output folder | First research lead | Reference source | Affected / total TPM | TDR |
|---|---|---|---|---:|---:|
| FASTQ · AUTO | `auto_fastq/` | ATAD3A | Cells-Cultured_fibroblasts | 30.133 / 34.281 | 0.879 |
| BAM · AUTO | `auto_bam/` | ATAD3A | Cells-Cultured_fibroblasts | 30.133 / 34.281 | 0.879 |
| FASTQ · Retina | `from_fastq/` | ATAD3A | Retina | 1.708 / 2.945 | 0.580 |
| BAM · Retina | `from_bam/` | ATAD3A | Retina | 1.708 / 2.945 | 0.580 |

Values are rounded to three decimals. AUTO selects a reference source for review. It does not infer the sample tissue or diagnose a disease.

## Verify the output

- Confirm `status=complete` in each `run.json`.
- Compare `research_top3.tsv` across FASTQ and BAM within each mode. The two files in each pair should match byte for byte.
- Inspect `reverse_tissues.tsv` for 55 reference sources. In AUTO, `candidate_svs.tsv` contains just its header. The ranked research lead is in `research_top3.tsv`.
- Use the [research screen](../../docs/REVERSE.md) and [validation notes](../../docs/validation.md) to interpret the evidence. This fixture checks software behavior only.

[Historical v0.9.0 example](https://github.com/xlilab/PathoSV/blob/v0.10.0/examples/synthetic-report/README.md)
