# REACTR

**Rapid Exploration and Characterization Tool for Research** is a Snakemake workflow for comparative genomics and gene-family characterization. It combines genome and annotation preparation with sequence similarity searches, protein-domain analysis, evolutionary comparisons, annotation, visualization, and selected experimental-design workflows.

[![Fast validation](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-fast.yml/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-fast.yml)
[![Linux installation](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-linux-install.yml/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-linux-install.yml)
[![macOS installation](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-macos-install.yml/badge.svg)](https://github.com/natlee-the-anteel/reactrv1.0/actions/workflows/test-macos-install.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

## Contents

- [Overview](#overview)
- [Capabilities](#capabilities)
- [Important scope and interpretation notes](#important-scope-and-interpretation-notes)
- [Installation](#installation)
- [Configure a run](#configure-a-run)
- [Run REACTR](#run-reactr)
- [Outputs and provenance](#outputs-and-provenance)
- [Testing and validation](#testing-and-validation)
- [Reference benchmarks](docs/reference_benchmarks.md)
- [Version and archive provenance ledger](docs/release_provenance_ledger.md)
- [Heredity Computer Note and evidence package](docs/manuscript/README.md)
- [Controlled Arabidopsis–rice benchmark results](docs/benchmarks.md)
- [REACTR user manual](docs/manuscript/user_manual.md)
- [Documentation and repository map](#documentation-and-repository-map)
- [Citation and licensing](#citation-and-licensing)
- [Acknowledgements](#acknowledgements)

## Overview

REACTR is designed around a target organism, a base/reference organism, and one or more protein query families. The workflow retrieves or prepares the relevant genome, proteome, and annotation inputs, then schedules analyses around the submitted query families and detected protein domains.

The project is intended primarily for plant comparative-genomics and gene-family studies, including work with non-model or incompletely annotated species. It can be configured for other organisms when suitable assemblies, proteomes, annotations, and tool support are available. Results remain dependent on the quality and compatibility of those inputs.

The recommended entry point is a single Snakemake DAG that includes dataset preparation and downstream analysis. The historical root `Snakefile` and separate stage-specific Snakefiles remain available for compatibility.

## Capabilities

### Data acquisition and preparation

- Retrieves genome assemblies, protein FASTAs, and GFF3 annotations from NCBI Datasets using configured taxon IDs and/or explicit assembly accessions.
- Validates downloaded ZIP archives before extraction and records source assembly metadata, file sizes, and checksums.
- Filters and transforms GFF3 annotations, builds annotation and sequence indexes, and prepares protein search databases.
- Resolves GFF3 relationships across CDS, transcript, and gene features.
- Preserves protein isoforms by default, with an explicit `longest` representative-isoform option and an auditable mapping table.
- Reconstructs strand-aware, phase-aware spliced CDS sequences from genomic FASTA and GFF3 inputs.
- Builds species-scoped identifiers and inputs for within-species duplication and cross-species synteny analyses.

### Homology and protein-domain analysis

- Runs BLASTP searches of submitted query proteins against the target proteome and uses genuine, validated BLAST tabular output.
- Runs reciprocal/cross-species and within-species DIAMOND comparisons as part of dataset preparation.
- Scans query proteins against Pfam with HMMER and separates proteins by detected domain.
- Records query-level HMMER outcomes as success, no-hit, skipped, or failed states rather than treating all empty outputs alike.

### Evolutionary and comparative analysis

- Runs MCScanX within species and across the target/base comparison to identify collinear blocks and duplication relationships.
- Extracts within-species duplication pairs and cross-species syntenic pairs as distinct analysis products.
- Aligns protein families with MUSCLE and infers phylogenies with IQ-TREE.
- Supports optional phylogeny trimming and outgroup configuration.
- Extracts paired coding sequences, creates codon alignments, and calculates Ka/Ks where the relevant inputs and tools support the calculation.

### Annotation, regulatory analysis, and visualization

- Extracts gene annotations and domain-associated genes from GFF3/annotation databases.
- Maps selected spliced CDS sequences to the genome with GMAP.
- Extracts promoter sequences and performs promoter motif analysis with MEME.
- Calculates protein molecular weight, isoelectric point, and additional physicochemical properties.
- Designs primers with Primer3 and evaluates primer matches using EMBOSS Primersearch.
- Produces gene-structure and chromosome-location visualizations.

### Optional or separately licensed analyses

- FlashFry is integrated for CRISPR guide discovery/scoring; read the limitation below before using these results experimentally.
- DeepLoc2 code is present but is not enabled in the default main-workflow include list. It requires separate access and licensing through DTU and is not installed automatically.
- Further planned capabilities should be treated as future work unless they are implemented, enabled, and validated in the current release.

See [methods and module reference](docs/methods.md) for the workflow-stage map and [optional tools and licenses](docs/optional_tools_and_licenses.md) for third-party requirements.

## Important scope and interpretation notes

- **CDS is not full-length mRNA.** REACTR's reconstructed sequence outputs contain spliced coding DNA only; UTRs and non-coding transcript exons are excluded. See [CDS reconstruction semantics](docs/cds_reconstruction.md).
- **CRISPR output is not yet a genome-locus-validated design.** The current FlashFry rule consumes spliced CDS sequence, which omits introns and therefore is not, by itself, a suitable genomic reference for validating guide locations or genomic off-targets. Treat these outputs as exploratory only; independently validate guides against the genomic locus and the appropriate whole-genome reference before experimental use.
- **DeepLoc2 is optional and license-restricted.** It is not part of the default run.
- **A no-hit, skipped, and failed result are different states.** Inspect the relevant status artifacts and logs rather than interpreting every missing downstream file as a biological negative.
- **Automated tests are not biological validation.** The offline suite exercises parsers, transformations, configuration, provenance, safety checks, and small workflow fixtures. It does not prove accuracy across representative real genomes or replace a full end-to-end study. The tiny `.test/fixture/` workflow only counts synthetic TSV rows and does not execute REACTR's BLASTP, HMMER, alignment, phylogeny or synteny modules.
- **Measured performance is workload- and host-specific.** Nine controlled four-core replicates are archived for nested 1/5/20-family Arabidopsis–rice workloads. Median timed wall times were 79.0, 112.7 and 192.4 minutes. Hosted-runner CPU models varied and external-asset cache state differed; these are descriptive observations, not a portable scaling law. See [benchmark methodology and results](docs/benchmarks.md).

## Installation

### Supported systems

The setup script supports Linux (x86_64 and aarch64) and macOS (Apple Silicon and Intel). On Windows, use WSL2. A working compiler toolchain and standard download utilities are required for the external tools that are built or fetched.

### Automated setup

From a terminal:

```bash
git clone https://github.com/natlee-the-anteel/reactrv1.0.git
cd reactrv1.0
bash setup.sh
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate reactr
```

The installer bootstraps Miniforge when Conda is not available at the configured location, creates or updates the `reactr` environment, downloads the pinned FlashFry and MCScanX assets, downloads Pfam 39.0 and verifies its published checksum before decompression, checks controller imports and executables, parses the workflow, and creates the declared Snakemake rule environments. It does not modify shell startup files and is designed to be rerunnable.

**Version pinning for published analyses:** the commands above clone the current default branch and are a convenient installation path, not an immutable code version. The archived full Arabidopsis–rice study used source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`; the controlled 1/5/20-family benchmark used `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`. To inspect/reproduce the exact full-study source, run `git checkout 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a` after cloning. These historical evidence runs used different revisions. A new semantic release and Zenodo record matched to one final revision remain publication gates.

Useful setup overrides:

- `REACTR_ENV_NAME`: choose a different Conda environment name.
- `MINIFORGE_PREFIX`: choose the Miniforge installation prefix.
- `CONDA_EXE`: provide the Conda executable explicitly.
- `REACTR_INSTALL_ASSETS=0`: skip external asset installation when the required assets are already present at the expected repository paths.

If Conda is installed outside `$HOME/miniforge3`, source that installation's shell hook instead of the example activation line. Full setup details and HPC/container notes are in the [installation guide](docs/installation.md).

## Configure a run

The catalog entry point `workflow/Snakefile` reads `config/config.yaml`. The historical root `Snakefile` and stage-specific loader use the root `config.yaml`. The two tracked example configuration files are kept synchronized for compatibility; when editing configuration, keep both copies in step.

At minimum, configure:

1. **Target and base organisms.** Set `assembly_accessions.target` and `assembly_accessions.base` to the NCBI Assembly accessions to use. Explicit accessions are required by default for reproducible runs. Taxonomy IDs may also be recorded in `taxon_ids`.
2. **Query families.** Add one or more named protein FASTA records under `queries`. Each query entry is multiline FASTA text with at least one header line beginning with `>`.
3. **Analysis settings.** Review `isoform_policy`, `mcscanx`, `thresholds`, `resources`, and optional `phylogeny` settings for the study.

Taxonomy-based assembly discovery is an exploratory opt-in: set `allow_taxon_discovery: true` only when an explicit assembly accession is not supplied. REACTR then requires NCBI to resolve exactly one assembly; ambiguous selection fails rather than silently choosing an assembly.

Configuration references:

- [Configuration overview and validation](config/README.md)
- [Detailed user-facing parameters and thresholds](docs/user_configuration.md)
- [MCScanX parameter semantics](docs/mcscanx_parameters.md)
- [Local and Slurm resource profiles](docs/resources.md)

Validate edits before starting a large run:

```bash
python -c 'import yaml; from pathlib import Path; import sys; sys.path.insert(0, "bin"); from config_validation import validate_user_config; validate_user_config(yaml.safe_load(Path("config/config.yaml").read_text()))'
```

## Run REACTR

From the repository root, first inspect the planned workflow:

```bash
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 8 --dry-run
```

Then execute it by removing `--dry-run`:

```bash
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 8
```

The workflow catalog entry point and root `Snakefile` schedule data preparation and downstream analyses in one DAG. For a local profile, use:

```bash
snakemake -s workflow/Snakefile --profile profiles/local --use-conda --conda-frontend mamba
```

The stage-specific entry points remain available for users who explicitly need separate stages:

```bash
# Dataset preparation only
snakemake -s scripts/LoadDatasets.smk --use-conda --conda-frontend mamba --cores 8

# Main analysis only, after the required dataset inputs already exist
snakemake -s scripts/MainPipeline.smk --use-conda --conda-frontend mamba --cores 8
```

For HPC execution, adapt the site-neutral Slurm profile to the cluster's account, partition, QoS, scratch, and executor-plugin requirements. See [resource profiles](docs/resources.md).

## Outputs and provenance

Principal outputs are organized by species and query:

- `data/genome/{group}/`: genome FASTA, annotations, reconstructed CDS, indexes, download records, and assembly provenance.
- `data/proteome/{group}/`: protein FASTA and search databases.
- `data/mcscanx/`: species mappings, within-species duplication products, and cross-species synteny/collinearity products.
- `output/{query}/`: query-scoped BLAST, HMMER/domain, alignment, phylogeny, annotation, visualization, primer, and other enabled analysis outputs.
- `reports/`: human-readable run summary and machine-readable run metadata when generated.

After the dataset manifests exist, generate a run report:

```bash
python bin/run_report.py \
  --manifest data/genome/target/provenance_manifest.json \
  --manifest data/genome/base/provenance_manifest.json
```

The report summarizes the recorded assemblies, input checksums, software, databases, and workflow revision. Per-run resource metrics remain unavailable unless collected by that run; the separate controlled case-study benchmark is documented in [the benchmark report](docs/benchmarks.md). See [run provenance](docs/run_provenance.md) and [report generation](docs/inputs_outputs.md).

The archived [validation summary](docs/validation/REACTR-Validation-Summary-Table.pdf) is retained under `docs/validation/`. The legacy project README also referenced a [Harvard Dataverse collection](https://dataverse.harvard.edu/dataverse/reactr) for raw and example outputs. Verify the collection's current records, files, and DOI before citing it as a reproducible case study; its availability and contents were not independently verified in this review.

## Testing and validation

Install the development dependencies and run the local checks:

```bash
python -m pip install -r dev/requirements-dev.txt
bash -n setup.sh scripts/setup.sh
ruff check --select E4,E7,E9,F bin/config_validation.py tests/test_offline_regressions.py
ruff format --check tests/test_offline_regressions.py
python -m pytest -q
```

GitHub Actions separates deterministic checks from external-data installation checks:

- **Fast validation** runs the offline tests, configuration checks, catalog rulegraph generation, and tiny local workflow fixtures.
- **Linux and macOS installation checks** exercise the installer and required tool/runtime setup on their respective platforms.
- **Full real-data integration** is manually triggered because it downloads reference data and consumes substantial compute, memory, and disk.

A passing offline CI run validates code-level contracts and the tested workflow wiring; it is not evidence that all external-tool combinations, NCBI downloads, large-scale resource behavior, or biological conclusions have been independently validated. See [CI details](docs/ci.md) and [test coverage](tests/README.md).



### One-command automated validation

Install the development dependencies and run the offline quick profile:

    python -m pip install -r dev/requirements-dev.txt
    python bin/validate_reactr.py --profile quick

Each run writes uniquely named JSON, Markdown, and log artifacts under validation-results/. The quick profile runs the regression suite, config validation, Snakemake rulegraph checks, and deterministic workflow fixtures without downloading NCBI data or large databases. It validates software and workflow behavior, not biological accuracy. See [automated validation](docs/automated_validation.md) for prerequisites, report semantics, and limitations.

## Documentation and repository map

Start with the [documentation index](docs/README.md) and [repository layout guide](docs/repository_layout.md). The main repository areas are:

| Path | Purpose |
| --- | --- |
| `workflow/` | Snakemake Workflow Catalog entry point, controller/rule environments, and configuration schema |
| `modules/` | Main query/domain analysis rules |
| `LoadDatasets_modules/` | Genome/proteome retrieval, preparation, synteny, indexing, and provenance rules |
| `scripts/` | Installer implementation, stage-specific workflow entry points, and shared helpers |
| `bin/` | Validation, parsing, identifier, provenance, reporting, and safety utilities |
| `config/` | Catalog-facing configuration and user guide; root `config.yaml` remains for compatibility |
| `profiles/` | Local and Slurm execution profile templates |
| `tests/` | Unit/regression tests and small synthetic fixtures |
| `docs/` | Installation, methods, input/output, validation, operations and manuscript documentation |
| `docs/validation/` | Validation summary document and supporting materials |
| `docs/manuscript/` | Heredity Computer Note draft, user manual, evidence matrix, software inventory and supplementary-data map; prior research draft archived |
| `dev/` | Pinned development and validation dependencies |
| `benchmarks/` | Controlled benchmark protocol, generated workloads and replicate records |
| `docs/diagrams/` | Dataset-preparation and main-workflow diagrams |

## Citation and licensing

GitHub's **Cite this repository** interface reads the repository's `CITATION.cff`. Please cite REACTR and the underlying tools/databases used in an analysis. The current `CITATION.cff` lists [Zenodo DOI 10.5281/zenodo.18306541](https://doi.org/10.5281/zenodo.18306541). An older README snapshot from 23 October cited `10.5281/zenodo.21432121`; these identifiers have not yet been reconciled against live Zenodo record metadata. Do not treat either DOI as a verified archive of the exact study revision until that check is complete. See [release and citation notes](docs/release_and_citation.md).

The repository code is distributed under the [MIT License](LICENSE). Third-party software, databases, and restricted tools retain their own terms; see [third-party notices](THIRD_PARTY_NOTICES.md) and the [optional tools/license review](docs/optional_tools_and_licenses.md).

## Acknowledgements

The author conducted consultation calls with Prof. Zhiyong Wang, Dr. Jeffrey Groh, Shane Brubaker, and Dr. Lindy Jensen for advice on infrastructure changes, though this release does not necessarily reflect their views, nor does their inclusion constitute an endorsement of this code's content. The author would also like to thank Prof. Morton Nielson at the Technical University of Denmark for granting access to Deeploc (subcellular localization prediction).
