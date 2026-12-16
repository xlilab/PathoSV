# Validation and interpretation

## Version and acceptance

PathoSV 0.10.0 has a Linux archive of 365,586,706 bytes with SHA-256 9828f3c61dab7eac8cc71c0782bd350277fb35950601a051922968e42c3065ba. Use the local archive and matched installer. See [the research screen](../REVERSE.md) for the extra checks and archived reference limitations.

The full test suite includes 81 tests. Clean installation also checks paired synthetic FASTQ and BAM inputs with and without a tissue. These tests evaluate reproducibility and software behavior. No clinical accuracy is inferred.

For a single disease-gene deletion, the report checks the pinned reference files, transcript identifiers and target-tissue score. It plots the affected transcripts’ summed TPM divided by total gene TPM. A zero denominator yields an undefined ratio. The low-expression cue (total TPM below 1) is descriptive. This reference-based fraction does not measure expression loss in the individual. The report retains the source evidence if plotting is unavailable.

## Evidence interpretation

- Technical credibility, tissue dosage disruption and disease-context evidence are distinct.
- An unmatched background reference means unknown frequency. Historical numeric zero can be a placeholder; check `background_match_status` and `background_match_count`.
- The published multi-cohort AF reference is retained. Additional raw recurrence screening defaults to 196 1KG samples; blank GTEx recurrence means unassessed, not absent.
- Check the exact GRCh38 reference, run completion, source revision and annotation versions. A BAM dictionary without MD5 cannot establish complete reference identity.
- A completed analysis can produce an empty primary candidate table; this cannot rule out disease.
- Do not use the regional synthetic test reference for real samples.

Use the [technical documentation](linux-usage.md) for detailed output fields and evidence modes. The original paper calling workflow is distinct from the automated release profile.

## Continuous source checks

The lightweight CI verifies CODE.sha256, checks Python and Bash syntax and runs 18 resource-independent regression tests (read-depth QC, paired-depth evidence, calibration, ploidy boundaries, coding overlap and conservative review routing). It uses no patient data, reference downloads, packed runtime or annotation database. It does not replace the full 81-test and synthetic FASTQ/BAM release acceptance.

[Historical v0.9.0 synthetic output preview](../examples/synthetic-report/README.md).

[Offline release verification](https://github.com/xlilab/PathoSV/actions/workflows/offline-release.yml) downloads the 15 pinned v0.10.0 assets, checks their digests and installs the runtime. It verifies both the dedicated source archive and the current checkout against that runtime. It runs on changes to the release workflow, version or install scripts, and can be launched manually.
