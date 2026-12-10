# Third-party runtime components

The PathoSV code and citation are linked at https://github.com/xlilab/PathoSV and https://doi.org/10.1186/s13073-026-01653-7.

- The supplied detector is Manta 1.6.0. The package's component provenance identifies its Linux build. The corresponding upstream source and license are available at https://github.com/Illumina/manta/tree/v1.6.0.
- CPython 2.7.18 is compiled from the upstream source at https://www.python.org/downloads/release/python-2718/ and is used for the Manta workflow. Its license is under `legacy-python/LICENSE`.
- The component builds and hashes for the packed Python 3, BWA and samtools environment are in `linux-release.lock`. Package license files are retained within the environment where supplied by the upstream packages.
- The receiving institution supplies the GRCh38 alignment reference and PathoSV annotation files. Record their provenance, release, checksums and applicable terms for each deployment.
