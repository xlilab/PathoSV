# Synthetic result example

**PathoSV v0.9.0 · Synthetic01 · Retina · GRCh38 regional test fixture**

This is a deliberately limited preview derived from the actual regional FASTQ/BAM acceptance test of the v0.9.0 scientific source (frozen commit `7aef3c483715ae36527711deb143720a2b405764`). The two input modes completed and the 26 acceptance tables were identical. The reads and test variants are synthetic; this is not a patient report or an assessment of whole-genome performance.

## Run overview

| Field | Observed value |
|---|---|
| Status | complete |
| Records after inversion conversion | 5 |
| Eligible SVs | 4 |
| Rare-screened SVs | 4 |
| TDR-prioritized SVs | 3 |
| Unique TDR-prioritized SV–gene pairs | 3 |
| Tissue | Retina |
| Additional raw recurrence profile | GRCh38-Manta-1KG-20261214 |

## Event-level preview

Selected columns of `candidate_svs.tsv`; TDR rounded to three decimal places for display. Row labels below are explanatory, not variant identifiers.

| Event type | Maximum TDR | Technical tier | Background match | AF |
|---|---:|---|---|---|
| INV | 0.999 | exploratory | no_match (0 records) | unknown |
| DEL | 0.580 | high_confidence | no_match (0 records) | unknown |
| DUP | 0.375 | high_confidence | no_match (0 records) | unknown |

A high TDR is not itself evidence of pathogenicity. Technical credibility and tissue-level dosage effects are separate. All three shown records belong to the standard review group. In this synthetic run, no patient phenotype context was provided. No patient-specific inference can be made. The additional GTEx raw recurrence field is unassessed; lack of a background match is not a measured frequency of zero.

## View the full local reports

Install the official [v0.9.0 Linux bundle](https://github.com/xlilab/PathoSV/releases/tag/v0.9.0) following [INSTALL.md](../../INSTALL.md). The installer generates:

- `PathoSV-offline-test/from_fastq/PathoSV_clinical_review.html` — patient-context research review.
- `PathoSV-offline-test/from_fastq/PathoSV_report.html` — technical evidence and candidate review.
- `PathoSV-offline-test/from_fastq/run.json` — provenance and completion record.

The corresponding BAM results are in `from_bam/`. This public preview deliberately omits coordinates, gene identifiers, source-resource records, raw reads, internal paths and detailed clinical knowledge. It does not redistribute the full output files or databases.

See [validation and limitations](../../docs/validation.md).
