# PathoSV 0.10.0 source checkout

The public branch provides the application source and pins the required resource snapshot by SHA-256. Obtain the Linux offline bundle from the [v0.10.0 release](https://github.com/xlilab/PathoSV/releases/tag/v0.10.0). For the tested offline procedure start with START_HERE.md in the extracted **Linux bundle**. A GitHub source ZIP excludes data tables, aggregate databases, clinical knowledge, the runtime and the synthetic reads. Use the supplied checksum before extracting the separate Linux bundle.

For the original 0.10.0 verification script use the [dedicated source archive](https://github.com/xlilab/PathoSV/releases/download/v0.10.0/PathoSV-0.10.0-source.tar.gz) and [verification instructions](../INSTALL.md#source). The automatic tag checkout omits a pinned review-flags file. The current branch includes that file.

## Check the source

Use Linux x86-64 with Python 3.11, NumPy, pandas, samtools and BWA. The exact Python 3 tool builds are listed in [the release lock file](../deploy/linux-release.lock). For full calling, install Manta 1.6.0 with its original directory layout and a Python 2.7 interpreter for that caller on PATH. The Python 3 environment and legacy runtime must remain separate. Use only locally trusted data. No cloud upload is required.

From the root of this branch, run the following in a clean environment with the dependencies installed.

```sh
python3 tools/install_resources.py /path/to/PathoSV-0.10.0-linux-x86_64
(cd ref_dir && sha256sum -c ../annotation_files.sha256)
sha256sum -c clinical_knowledge.sha256
python3 tools/prepare_giab.py
python3 tools/check_source.py
PYTHONPATH=. python3 -m unittest discover -s test -p 'test_*.py'
python3 pathosv.py tissues
```

The installer copies only pinned resources from the local bundle and does not replace incompatible files. The GIAB preparation step verifies the supplied index. If the index is absent it retrieves five public GRCh38 v3.3 tracks and verifies each SHA-256. To avoid network access, give it `--tracks /path/to/five-bed-gz-files` with the original filenames or `--from-bundle /path/to/PathoSV-0.10.0-linux-x86_64`. The binary index must match the pinned digest. Its reference compression uses zlib 1.3.2. If another zlib produces different bytes, use the verified offline bundle or the pinned version. No patient information is read during preparation.

For source runs, use `python3 pathosv.py` for `prepare-reference`, `check-reference`, `tissues`, `run` and `sv-confidence`. See the [README](../README.md) for examples. The `bin/pathosv init`, `doctor` and `bin/self-test` commands are for the offline bundle. Files under deploy/portable and the fixture checks in test/verify.py are used when assembling that bundle. The historical paper workflows are on the [paper-2026 branch](https://github.com/xlilab/PathoSV/tree/paper-2026). Do not mix reference snapshots.

## Reference and evidence scope

The built-in disease knowledge snapshot is the one pinned by clinical_knowledge.sha256. The GenCC/ClinGen helper under deploy/portable illustrates the underlying gene assertion import only. It does not recreate the complete disease and HPO index. Existing research sites may supply compatible, separately authorized resources as described in README.md. Neither the private evidence database nor a GTEx recurrence extension is required for the public workflow.

For research use. The release does not provide validated diagnostic exclusions, clinical sensitivity or specificity. Please report software issues with synthetic examples only.
