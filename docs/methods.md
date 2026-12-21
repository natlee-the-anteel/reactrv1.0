# Methods and module reference

REACTR is a Snakemake workflow for comparative gene-family exploration. It
combines NCBI assembly retrieval and preprocessing with sequence similarity,
domain, phylogenetic, annotation, synteny, primer, and optional CRISPR analyses.
The enabled stages and outputs are defined by the checked-in Snakefiles and
configuration; optional tools require their own dependencies and inputs.

## Data preparation
The `LoadDatasets_modules/` stage retrieves genome, proteome, and annotation
data for configured target and base organisms. It processes GFF3, extracts
spliced CDS, prepares search databases, and generates species-scoped
identifiers and synteny inputs. Assembly downloads and resolved-accession
details are recorded in download provenance.

## Query-family analysis
The `modules/` stage prepares named protein query families, performs sequence
search and HMMER domain discovery, and schedules query-scoped downstream jobs.
Analysis families include multiple sequence alignment and phylogeny,
domain/motif analysis, gene annotation and structure, chromosomal
visualization, promoter analysis, primer design/search, and CRISPR guide
discovery where dependencies and inputs are available.

## Validation and interpretation
Tests cover parsers, configuration validation, provenance, archive safety,
scientific QC, and small offline workflow fixtures. They do not establish
biological accuracy for arbitrary genomes. Interpret BLAST/HMMER hits,
gene models, synteny, trees, and primer candidates using documented
thresholds and limitations. See [tests](../tests/README.md).

| Area | Source |
| --- | --- |
| Main analysis rules | `modules/*.smk` |
| Dataset preparation | `LoadDatasets_modules/*.smk` |
| Stage entry points | `Snakefile`, `scripts/MainPipeline.smk`, `scripts/LoadDatasets.smk` |
| Configuration validation | `bin/config_validation.py` |
| Run provenance | `bin/run_provenance.py`, `LoadDatasets_modules/09_provenance.smk` |
| Conda rule environments | `workflow/envs/*.yaml` |
