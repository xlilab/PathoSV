# 0.9.0 · 2026-12-14

Research distribution for Linux x86-64. [Chinese deployment guide](START_HERE.md) · [Source setup](SOURCE_SETUP.md) · [Original study](https://doi.org/10.1186/s13073-026-01653-7)

- One workflow supports paired FASTQ or a matched coordinate-sorted BAM for a single GRCh38 genome. The offline distribution includes a self-test and versioned checksums.
- Technical evidence, tissue-specific dosage effects and patient-context review are reported separately. Supplementary tables retain uncertain events for follow-up.
- The published multi-cohort AF table is unchanged. The extra raw recurrence screen covers 196 1KG samples. Missing GTEx raw recurrence is explicitly unassessed. No per-individual background call index is included.
- In retrospective regression across 40 development cases, all 34 historical targets kept their review destinations compared with RC22 in each mode. Research candidates changed because the background resources differ. The historical targets, paired synthetic inputs and event counts do not establish clinical performance. No clinical deployment or independent validation is claimed.
- The optional extended evidence database is not included. Check annotation dates and applicability before interpreting any result.

## Offline bundle distributed by the Xin Li Lab

`PathoSV-0.9.0-linux-x86_64.tar.gz` · 352,750,432 bytes

SHA-256 `fa0b36f97f5bd87070e8ed529f14b0a44f70a5f55e455a92af7ec0fdd0c0df3f`

Use the matching .sha256 file for the Linux archive. The GitHub source archive is a different artifact. Please cite the article in CITATION.cff and record version 0.9.0, revision, inputs and selected resource profile.
