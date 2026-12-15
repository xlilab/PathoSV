# Validation and interpretation

## Version and acceptance

The release source is tagged [v0.9.1](https://github.com/xlilab/PathoSV/tree/v0.9.1). The corresponding Linux archive contains 354,569,330 bytes with SHA-256 `15bab9d455b18c8f02960159061a8596fbb1a385754c7424a9da241082410349`.

All 60 automated checks passed. For the regional synthetic FASTQ and BAM tests, the same 26 result tables were byte-identical across both input modes and releases 0.9.0 and 0.9.1. We replayed 40 archived cases in two modes (80 reports). All 47 eligible deletion records reproduced the original gene-specific TDR. Six inversion records retained the original evidence. The two modes reuse the same cases. This was a report replay, without full reprocessing of the original reads or independent clinical validation.

For a single disease-gene deletion, the report checks the pinned reference files, transcript identifiers and target-tissue score. It plots the affected transcripts’ summed TPM divided by total gene TPM. A zero denominator yields an undefined ratio. The low-expression cue (total TPM below 1) is descriptive. This reference-based fraction does not measure expression loss in the individual. The report retains the source evidence if plotting is unavailable.

## Evidence interpretation

- Technical credibility, tissue dosage disruption and disease-context evidence are distinct.
- An unmatched background reference means unknown frequency. Historical numeric zero can be a placeholder; check `background_match_status` and `background_match_count`.
- The published multi-cohort AF reference is retained. Additional raw recurrence screening defaults to 196 1KG samples; blank GTEx recurrence means unassessed, not absent.
- Check the exact GRCh38 reference, run completion, source revision and annotation versions. A BAM dictionary without MD5 cannot establish complete reference identity.
- A completed analysis can produce an empty primary candidate table; this cannot rule out disease.
- Do not use the regional synthetic test reference for real samples.

Use the [frozen technical documentation](https://github.com/xlilab/PathoSV/blob/v0.9.1/docs/linux-usage.md) for detailed output fields and evidence modes. The original paper calling workflow is distinct from the automated release profile.

## Continuous source checks

The lightweight CI checks Python and Bash syntax and runs 18 resource-independent regression tests (read-depth QC, paired-depth evidence, calibration, ploidy boundaries, coding overlap and conservative review routing). It uses no patient data, reference downloads, packed runtime or annotation database. It does not replace the full 60-test and synthetic FASTQ/BAM release acceptance.

[Actual synthetic output preview](../examples/synthetic-report/README.md).
