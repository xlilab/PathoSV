# Changelog

## 0.10.0 — tissue and disease exploration (2026-12-16)

- Added optional tissue selection, reference expression ranking across 55 sources and up to three research leads. See [methods and limits](docs/REVERSE.md).
- Added aggregate frequency checks, retrocopy review and safeguards for imprecise calls. Research ranking leaves clinical tiers unchanged.
- [Full offline bundle](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-linux-x86_64.tar.gz) · [Installation and source verification](INSTALL.md)
- Post-release repository maintenance restored the pinned background flags file to the source checkout and added manifest checks. The frozen tag and runtime are unchanged.
- [Original release notes](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/RELEASE_NOTES.md) · [Bundled quick start](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/START_HERE.md) · [Deployment handout](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-deployment-guide.md)

## 0.9.1 — interactive review reports (2026-12-15)

- Added printable summaries for single, multiple and empty candidate sets, with full original evidence retained.
- Added transcript tracks and 55-tissue TDR comparisons for eligible deletions.
- Updated the installer and source checks for the pinned 0.9.1 runtime. Analysis modules, resources and candidate routing are unchanged.
- [Release notes](https://github.com/xlilab/PathoSV/releases/tag/v0.9.1) · [Validation](https://github.com/xlilab/PathoSV/blob/v0.9.1/docs/validation.md)

## 0.9.0 — research distribution (2026-12-14; GitHub release published 2026-12-15)

- Unified single-sample short-read WGS FASTQ/BAM workflow, tissue dosage annotation and event-level reports.
- Fixed runtime and resource checksums, synthetic acceptance tests and version provenance.
- Separate additional raw recurrence evidence for 196 1KG samples; GTEx raw recurrence unassessed by default.
- Public release includes the identical complete Linux bundle, installer, source verification helper and checksums.

See [frozen release notes](https://github.com/xlilab/PathoSV/blob/v0.9.0/RELEASE_NOTES.md) and [release assets](https://github.com/xlilab/PathoSV/releases/tag/v0.9.0).

## Repository organization

The current-source portal retains the published paper workflow in [paper-2026](https://github.com/xlilab/PathoSV/tree/paper-2026). Documentation and repository organization changes do not change the v0.9.0 tag, archive or scientific implementation.
