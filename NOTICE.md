# Third-party runtime components

The PathoSV code and citation are linked at https://github.com/xlilab/PathoSV and https://doi.org/10.1186/s13073-026-01653-7.

- The supplied detector is Manta 1.6.0. The package's component provenance identifies its Linux build. The corresponding upstream source and license are available at https://github.com/Illumina/manta/tree/v1.6.0.
- CPython 2.7.18 is compiled from the upstream source at https://www.python.org/downloads/release/python-2718/ and is used for the Manta workflow. Its license is under `legacy-python/LICENSE`.
- The component builds and hashes for the packed Python 3, BWA and samtools environment are in `linux-release.lock`. Package license files are retained within the environment where supplied by the upstream packages.
- The receiving institution supplies the matching GRCh38 alignment reference. The distribution includes seven annotation tables from the PathoSV repository. The exact v0.9.0 resource inventory is recorded in [RESOURCE_MAP.sha256](https://github.com/xlilab/PathoSV/blob/v0.9.0/RESOURCE_MAP.sha256); the seven original annotation tables are listed in [annotation_files.sha256](https://github.com/xlilab/PathoSV/blob/v0.9.0/annotation_files.sha256). Record their provenance, release, checksums and applicable terms for each deployment.

## Clinical data credits

- GenCC and ClinGen, 2026-12-12. https://pub.clinicalgenome.org/download and https://www.clinicalgenome.org/docs/terms-of-use/
- Mondo Disease Ontology, 2026-12-01. https://mondo.monarchinitiative.org/ (CC BY 4.0, https://creativecommons.org/licenses/by/4.0/). PathoSV derives a subset index of synonyms, descendants and equivalent mappings.
- This product uses the Human Phenotype Ontology (2026-12-09). https://hpo.jax.org/ . Human Phenotype Ontology Consortium, Köhler et al., Nucleic Acids Research 2014, doi:10.1093/nar/gkt1026. Terms at https://human-phenotype-ontology.github.io/license.html . Matching rules and the derived search index are PathoSV-specific.

## Reference resources

- 1000 Genomes Project Consortium, Nature 526, 68–74 (2015), doi:10.1038/nature15393. Public 1KG sequences and alignments were used to derive aggregate Manta recurrence counts. See https://www.internationalgenome.org/data/ and https://www.internationalgenome.org/IGSR_disclaimer/ .
- PathoSV published research annotations, including GENCODE v26, GTEx tissue expression, the combined AF reference, MoDs and ClinVar 2024-10-27. See the original article and https://github.com/xlilab/PathoSV/tree/08631bc7b67390764b8e30da69553b22bcc3887a/ref_dir for provenance. The new recurrence index has no GTEx sample data.
- Genome in a Bottle genome stratifications v3.3, GRCh38, https://github.com/genome-in-a-bottle/genome-stratifications . Pinned source files and checksums are in giab33.json. Reference gaps derive from the UCSC hg38 gap track.
- BWA https://github.com/lh3/bwa and samtools https://www.htslib.org/ . See linux-release.lock for package builds. Third-party software and reference data remain subject to their respective terms. The repository license covers PathoSV code.

## Distribution and provenance boundary

The original combined population AF table is distinct from the additional 1KG aggregate recurrence index (196 samples); the latter excludes GTEx raw recurrence and per-individual call indexes. An unmatched AF record means unknown frequency, not zero. The optional extended evidence database is not part of the public v0.9.0 bundle. The historical paper snapshot above is preserved separately from the maintained main branch. The frozen release resource manifest identifies the exact distributed bytes, not a grant of permission. GPL-3.0 applies to PathoSV code; third-party data and binary components retain their own terms. Public availability and attribution alone do not establish permission to redistribute derived data. Resource-specific redistribution permissions must be verified independently.
