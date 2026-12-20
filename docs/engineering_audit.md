# REACTR engineering audit — baseline

**Repository:** `natlee-the-anteel/reactrv1.0`  
**Branch reviewed:** `main`  
**Baseline commit:** `d9b0d9c8b32e15a2b3d41ae070d7ac1f0b9ecd0e`  
**Audit purpose:** establish a source-level baseline for the REACTR 2.0 modernization.  
**Scope limitation:** this is a code and documentation review, not an independently reproduced biological validation study. Findings marked as risks require targeted tests or scientific review before behavior is changed.

## Executive summary

REACTR already has a meaningful Snakemake foundation: a root entry point, a modular main analysis workflow, a separate dataset-preparation workflow, YAML configuration, Conda environment specification, installation helper, workflow diagrams, citation metadata, and GitHub Actions workflows.

The main modernization need is to make the existing pipeline's biological transformations and workflow dependencies explicit and verifiable. In particular:

1. The documented user path requires separate dataset preparation and repeated main-workflow execution.
2. A rule named `convert_query_to_tsv` writes synthetic BLAST-like records with `MockTarget`, rather than results from a target-side similarity search.
3. The dataset download rule assembles CDS fragments for negative-strand features in a way that appears to preserve ascending genomic order after per-fragment reverse complementation. Transcript-order reconstruction needs correction and tests.
4. Some rules mutate declared inputs or have filesystem side effects.
5. The monolithic environment and mutable external downloads make long-term deployment and reproducibility harder.
6. There is no pytest suite or small offline fixture workflow in the baseline tree.
7. Several rules repeatedly parse or load large genome/annotation files, and thread/resource declarations are inconsistent.

No biological behavior was changed as part of this baseline issue.

## 1. Current repository architecture

### Entry points and workflow stages

- The root `Snakefile` loads `config.yaml` and includes `scripts/MainPipeline.smk`.
- `scripts/MainPipeline.smk` includes initialization plus analysis modules under `modules/`. The active modules cover setup/query preparation, query filtering, HMMER, alignment/phylogeny, domain analysis, annotation, GMAP, primers, conservation, visualization, and CRISPR. DeepLoc is present as a module but is commented out in the main include list.
- `scripts/LoadDatasets.smk` is a separate executable Snakefile. It includes the numbered rules under `LoadDatasets_modules/` for downloads, GFF processing, annotation DB creation, CDS extraction, proteome prep, alignments, synteny, and indexing.
- The default root `Snakefile` does not include the dataset loader. The README therefore instructs users to run dataset preparation separately before the main workflow.
- The README and `.github/workflows/test-linux-full-pipeline.yml` document/execute two main-pipeline invocations. The source-level reason appears to be dynamic domain and pair discovery during DAG construction (see Section 3).

### Inputs and configuration

- `config.yaml` uses fixed `target` and `base` species roles, with taxon IDs and assembly accessions.
- Query FASTA sequences are embedded directly in YAML under `queries:`.
- The same configuration file defines many internal output path templates and workflow artifact paths.
- Output paths are primarily rooted under `data/` and `output/{query}/`.
- The current structure is suited to a two-species/small-query use case, but does not yet expose a species/comparison manifest model for large batches.

### Dependencies and installation

- `environment.yaml` defines a large Conda environment combining many bioinformatics tools, Python packages, and pip-installed packages.
- Some direct dependencies are pinned, while others (for example, Snakemake, HMMER, and Samtools) are not pinned to explicit versions in the file. This is not a fully locked environment.
- `setup.sh` installs Miniforge when Conda is absent, creates or updates the environment, downloads FlashFry, builds MCScanX, downloads Pfam-A, runs `hmmpress`, and appends the repository's `bin/` and `preset/` paths to a shell startup file when needed.
- The setup script uses a Miniforge `latest` URL, downloads MCScanX from the upstream `master` branch archive, and downloads Pfam from a mutable `current_release` location. These locations can change over time.
- DeepLoc is documented as a separately licensed/academic-access dependency and should remain optional.

### Existing automation and validation

- `.github/workflows/test-linux-install.yml` runs `setup.sh` on Ubuntu.
- `.github/workflows/test-macos-install.yml` runs the setup script on an Apple Silicon macOS runner and checks selected executable paths.
- `.github/workflows/test-linux-full-pipeline.yml` is manually triggered and runs the dataset workflow followed by the main workflow twice, then uploads outputs as an artifact.
- The baseline repository tree has no `tests/` directory, pytest configuration, deterministic small-data test case, or automated unit-test workflow.
- The README contains case-study/validation descriptions and links to a Harvard Dataverse collection, but the results were not independently reproduced in this audit.

## 2. Confirmed source-level findings

These are behaviors visible in the baseline source. Their scientific impact should be addressed in the corresponding child issue, not in this baseline-only change.

| Priority | Location | Source-level finding | Why it matters / follow-up |
|---|---|---|---|
| Critical | `modules/02_query_filtering.smk`, rule `convert_query_to_tsv` | Writes BLAST-format-like rows with subject ID `MockTarget`, fixed 100% identity and fixed scores; it does not invoke BLAST. | Downstream code reads subject IDs from this file as search results. Issue 02 must trace the intended target-side search and remove/replace synthetic production output. |
| Critical | `LoadDatasets_modules/01_download.smk` | CDS features are collected/sorted by ascending genomic coordinate, and each negative-strand fragment is reverse-complemented before fragments are appended in that order. | Multi-exon negative-strand transcript order is therefore suspect. Compare and unify with `LoadDatasets_modules/04_cds_extraction.smk`; test exon order and phase. |
| High | `modules/04_hmmer.smk`, rule `run_hmmer_on_query` | The rule declares a FASTA as an input and rewrites that same path after filtering records. | Mutating a declared input violates the expected Snakemake dataflow and can affect other consumers/restarts. Write a separately declared cleaned FASTA output. |
| High | `modules/00_init.smk` and `scripts/MainPipeline.smk` | `get_domains()` uses a filesystem glob and `get_pair_names()` reads a generated pairs file while the Snakefile is evaluated; the main aggregation rule expands outputs from those results. | The initial DAG may not include downstream jobs for artifacts generated later in the same run. README and CI document a second invocation. Issue 08 should use an explicit dynamic-output strategy. |
| High | `modules/01_setup.smk`, rule `setup_output` | Executes `rm -rf outputs/` as part of a setup rule. | This is a broad, undeclared filesystem side effect (note the plural path differs from the configured `output/` path). Remove it from normal workflow execution and provide explicit safe cleanup if needed. |
| Medium | `modules/10_conservation.smk`, rule `extract_pair_cds` | Reads both complete CDS FASTA files into dictionaries for each pair-specific job. | Repeats whole-file parsing across pairs and can become expensive at scale. Issue 13 should benchmark indexed or batched extraction. |
| Medium | `modules/07_annotation.smk`, rule `extract_promoters` | Loads the genome FASTA into memory and scans CDS features for requested IDs. | This can repeat per query/domain and increase memory/runtime. Build an annotation lookup and use indexed genome access after profiling. |
| Medium | `modules/11_visualization.smk` | Per-domain visualization rules parse annotation data and search feature structures repeatedly. | Repeated GFF parsing may be expensive for large assemblies/many domains. Benchmark and reuse an indexed representation. |
| Medium | `LoadDatasets_modules/05_proteome_prep.smk` | The protein-to-gene mapping logic builds a simple mapping from GFF feature attributes and their `Parent` values. | NCBI GFF3 commonly represents CDS → transcript → gene hierarchy; validate the actual hierarchy and multi-isoform cases before relying on this mapping. Issue 07. |
| Medium | `LoadDatasets_modules/03_annotation_db.smk` | The feature-count log applies `len()` to the result tuple of a SQL `COUNT(*)` query. | This reports tuple length rather than the count value. Issue 17. |
| Medium | `LoadDatasets_modules/07_synteny.smk` | MCScanX arguments and comments/defaults need verification against the exact version being installed. | Do not adopt new values based on comments alone. Pin a release and verify CLI semantics before changing. Issue 03. |

## 3. Workflow dependency and usability risks requiring a focused refactor

- Dataset preparation and main analysis are exposed as separate Snakefiles, while the root `Snakefile` includes only the main analysis.
- The README requires the data-loading workflow to run first and documents two main-workflow passes.
- Domain discovery in `get_domains(query)` and pair discovery in `get_pair_names(query)` rely on files already present during workflow evaluation.
- The `rule all` target expands per-domain and per-pair outputs. These outputs are not fully represented in the first DAG if the discovery files are generated during the same invocation.
- The current fixed `target/base` paths make concurrent multi-comparison runs harder to isolate.
- Users are told to comment/uncomment `rule all` outputs to select analysis modules. This should become validated configuration switches or named targets rather than source edits.
- Optional DeepLoc is enabled by editing workflow source rather than a public configuration option.

These are architectural concerns; they are not fixed in Issue 00.

## 4. Reproducibility and publication-readiness risks

- The dependency environment mixes pinned and unpinned packages and does not fully lock transitive dependencies.
- External assets use mutable release pointers (`latest`, `master`, `current_release`) in the installer.
- The installer modifies shell startup files and downloads/builds non-Conda dependencies as part of setup.
- Assembly accessions are supported, but a provenance manifest recording resolved assemblies, database releases, checksums, configuration snapshot, and software versions is not yet part of the described output contract.
- The README DOI badge and `CITATION.cff` contain different Zenodo DOI values. This may reflect concept-versus-version DOI usage; verify and document rather than silently replacing either.
- The workflow has validation materials and a Dataverse link, but an independently reproducible benchmark protocol and machine-readable run manifest should be added.

## 5. Baseline test and command status

| Check | Baseline status | Reason / notes |
|---|---|---|
| Repository structure inspection | Completed through GitHub source/tree inspection | Reviewed the main branch tree and relevant configuration, setup, workflow, and rule files. |
| `pytest` suite | Not available in baseline repository | No `tests/`, pytest configuration, or dev requirements file existed in the baseline tree. Issue 00 adds a smoke-test scaffold. |
| Pytest executable | Available in the review environment (`pytest 9.0.2`) | This only confirms the runner is installed; it does not constitute a run against a local repository checkout. |
| `snakemake --lint` | Not run | Snakemake is not installed in the review execution environment. |
| `snakemake --dry-run` | Not run | Snakemake is unavailable, and no local repository checkout could be created in the review environment. |
| Full installation / integration run | Not run | Requires the supported Conda/platform setup, large external assets, and runtime not available in this source review. |
| Local Git checkout | Not obtained | The review environment could not resolve `github.com` for a clone. GitHub source and tree endpoints were inspected through the connected repository integration instead. |

Do not interpret unavailable checks as passing. Run them in the project environment or GitHub Actions after the PR is opened.

## 6. Proposed follow-up sequence

1. Issue 01: correct and test strand-aware CDS reconstruction.
2. Issue 02: replace synthetic target BLAST output with genuine search behavior.
3. Issues 03–07: validate synteny parameters, parsing, identifiers, duplication semantics, and GFF3 isoform hierarchy.
4. Issues 08–12: make the DAG single-invocation, rules side-effect safe, configuration validated, provenance explicit, and installation reproducible.
5. Issues 13–17: benchmark/optimize I/O and memory, declare resources, support batch execution, and resolve secondary defects.
6. Issues 18–20: expand deterministic CI, standardize the catalog layout, and prepare publication documentation/benchmarks.

## 7. Issue 00 changes

This baseline issue adds only:
- Repository-wide Copilot agent instructions.
- A pytest configuration and pinned development test dependency.
- A structural smoke test that checks the current core workflow entry points.
- Fixture-authoring guidance.
- This source-level audit.

It intentionally does not modify workflow rules, analysis parameters, installation behavior, biological algorithms, or scientific outputs.
