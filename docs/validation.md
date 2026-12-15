# Validation and interpretation

## Version and acceptance

The fixed v0.9.0 source commit is `7aef3c483715ae36527711deb143720a2b405764`. The corresponding Linux archive contains 352,750,432 bytes with SHA-256 `fa0b36f97f5bd87070e8ed529f14b0a44f70a5f55e455a92af7ec0fdd0c0df3f`.

The release acceptance includes 60 automated tests and comparison of 26 result tables from regional synthetic FASTQ and BAM runs. The historical regression across 40 development cases retained the review destinations of 34 historical targets against RC22 in both tested modes. These are technical and development-regression results, not independent clinical performance estimates or whole-genome sensitivity/specificity claims. See [release notes](../RELEASE_NOTES.md).

## Evidence interpretation

- Technical credibility, tissue dosage disruption and disease-context evidence are distinct.
- An unmatched background reference means unknown frequency. Historical numeric zero can be a placeholder; check `background_match_status` and `background_match_count`.
- The published multi-cohort AF reference is retained. Additional raw recurrence screening defaults to 196 1KG samples; blank GTEx recurrence means unassessed, not absent.
- Check the exact GRCh38 reference, run completion, source revision and annotation versions. A BAM dictionary without MD5 cannot establish complete reference identity.
- A completed analysis can produce an empty primary candidate table; this cannot rule out disease.
- Do not use the regional synthetic test reference for real samples.

Use the [frozen technical documentation](https://github.com/xlilab/PathoSV/blob/v0.9.0/README.md) for detailed output fields and evidence modes. The original paper calling workflow is distinct from the automated release profile.

## Continuous source checks

The lightweight CI checks Python and Bash syntax and runs 18 resource-independent regression tests (read-depth QC, paired-depth evidence, calibration, ploidy boundaries, coding overlap and conservative review routing). It uses no patient data, reference downloads, packed runtime or annotation database. It does not replace the full 60-test and synthetic FASTQ/BAM release acceptance.

[Actual synthetic output preview](../examples/synthetic-report/README.md).
