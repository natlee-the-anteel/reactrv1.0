# REACTR engineering review

> **Historical snapshot:** This review was performed on 20 December 2026 at commit `324c3f45363839c7f38049d7e122633c60766881`. Its baseline findings below predate the real Arabidopsis–rice study, OrthoDB/CDS evaluations, completed controlled benchmark, and manuscript integration. Use [the current manuscript evidence status](manuscript/evidence_status.md), [the research article package](manuscript/README.md), and the open publication-readiness issues for current status. This file is retained as an engineering-review history, not as a current publication-readiness verdict.


**Reviewed snapshot:** `main` at `324c3f45363839c7f38049d7e122633c60766881` (20 December 2026, local date).  
**Scope:** repository structure, workflow entry points, configuration/validation, installation, CI, tests, documentation, and publication metadata.  
**Limitations:** source-level review plus inspection of current GitHub Actions results. This is not an independently reproduced full-genome study, a formal security audit, or a scientific peer review.

## Executive assessment

REACTR has progressed substantially from its earlier baseline. It now has modular data-preparation and analysis rules, a combined single-DAG entry point, configuration validation, safer archive handling, genuine target-side BLAST results, strand/phase-aware CDS reconstruction, species-aware identifiers, assembly provenance, local/HPC profiles, offline regression tests, and a Snakemake Workflow Catalog entry point.

The current main-branch fast validation, Linux install, and macOS install workflows completed successfully on the reviewed commit. These results support the engineering foundation, but the offline checks are not substitutes for representative biological validation.

## Current capabilities

### Dataset preparation

- NCBI genome, proteome, and GFF3 acquisition with explicit assembly selection and archive validation.
- GFF3 filtering, BED conversion, annotation database creation, and sequence indexing.
- CDS extraction using shared strand-aware and phase-aware reconstruction.
- Proteome preparation, BLAST/DIAMOND database setup, species-scoped identifier remapping, and reversible isoform mapping.
- Within-species duplication classification and cross-species synteny/collinearity analysis as separate products.
- Per-assembly download records and provenance manifests with file checksums, metadata, software/platform details, workflow revision, and redacted configuration snapshots.

### Query and domain analysis

- Query-family FASTA generation and target-proteome BLASTP, with validation of BLAST outfmt-6 rows and identifiers.
- Base-proteome similarity searches and query-scoped pair discovery.
- HMMER/Pfam domain scanning, per-domain sequence extraction, and explicit success/no-hit/skipped/failed status reporting.
- Multiple sequence alignment and IQ-TREE phylogenetic inference, with optional trimming/outgroup controls.
- MEME protein-domain and promoter motif analysis; protein physicochemical property calculations.

### Annotation and downstream analysis

- Domain-associated CDS, gene, annotation, promoter, and selected-gene extraction.
- GMAP genomic mapping; gene-structure and chromosome-location visualization.
- Primer3 primer design and EMBOSS Primersearch.
- Codon alignment and Ka/Ks calculation for supported pairs.
- FlashFry guide discovery/scoring from spliced CDS input; this has the genomic-reference limitation documented in the README and CDS guide.
- DeepLoc2 integration exists in source but is commented out of the default main analysis and requires separate licensed access.

## Repository architecture

| Area | Responsibility |
| --- | --- |
| `workflow/` | Catalog entry point, Conda rule environments, configuration schema |
| `modules/` | Query/domain analysis rules |
| `LoadDatasets_modules/` | Assembly download, GFF3/CDS/proteome preparation, synteny, indexes, provenance |
| `scripts/` | Installer implementation, combined-stage compatibility entry points, and shared workflow helpers |
| `bin/` | Configuration, parsing, safety, identifier, provenance, and report utilities |
| `config/` | Catalog-facing config and user guide |
| `profiles/` | Local and Slurm templates |
| `tests/` | Offline regression tests and synthetic fixtures |
| `docs/` | User and developer documentation |
| `dev/` | Pinned development and validation dependencies |
| `benchmarks/` | Controlled benchmark protocol and measured replicate records |

The root `Snakefile` remains a compatibility route, while `workflow/Snakefile` is the catalog-facing recommended entry point. The catalog config is `config/config.yaml`; the root `config.yaml` is intentionally retained for legacy entry points. Those two production examples should remain byte-for-byte or structurally synchronized.

## Findings and recommended follow-up

### High priority

1. **Run a representative real-data validation matrix.** The repository's pytest suite is offline and deterministic. The full pipeline workflow is manually triggered, and this review did not confirm a fresh end-to-end run with the current revision. Run at least one well-annotated model species and one non-model/large genome pair, preserve the logs/outputs, and compare gene-family recovery, CDS translation/phase, synteny, trees, and primer results to independent references or manual curation.
2. **Correct the CRISPR reference design before claiming experimental readiness.** The current FlashFry input is spliced CDS. A genomic locus and whole-genome context are needed to assess guide placement and genomic off-targets. Keep this feature explicitly exploratory until the implementation uses appropriate genomic reference sequence and validation.
3. **Resolve the remaining archive-metadata check.** The maintainer confirms that DOI `10.5281/zenodo.18306541` resolves and it remains in `CITATION.cff`. Before describing it as the exact archive for a release commit, inspect the live record, DOI type, source revision, files, checksums and license. The resolver working does not by itself establish that correspondence.

### Medium priority

4. **Keep controller and rule environments distinct.** The controller manifest is `workflow/envs/controller.yaml`; focused shell-rule environments live alongside it in `workflow/envs/`. Keep their roles explicit and test the dependency boundaries.
5. **Keep the JSON schema and custom validator in lockstep.** The previous schema required `taxon_ids` even though the custom validator accepts a target/base selector via accessions, and it described assembly accessions as optional despite their default requirement. The schema should express the same conditional contract as `bin/config_validation.py`.
6. **Avoid repeated expensive setup work.** Pfam 39.0 is pinned and checksum-verified, but setup should call `hmmpress` only when one or more expected index files are absent or older than the HMM database. Preserve the ability to skip asset installation on shared HPC systems.
7. **Consolidate duplicate offline CI.** The previous `test-fast.yml` and `test-offline.yml` both installed the same development dependencies and ran the full pytest suite on every push and pull request. A single fast-validation workflow can run lint, unit tests, configuration validation, catalog parsing, both fixtures, and upload diagnostics once.
8. **Expand installer path filters.** Linux/macOS install workflows should also run when relevant helpers, schemas, config, and workflow entrypoints change—not just `setup.sh`, the environment YAMLs, workflow modules, tests, and workflow definitions.
9. **Continue migrating Python `run:` rules to isolated environments or script rules where practical.** Snakemake executes `run:` blocks in the controller environment, which keeps the top-level environment broad. Move groups only when imports, runtime paths, and execution behavior are covered by tests.

### Lower priority / maintainability

10. **Keep source paths stable until a coordinated refactor.** `modules/` and `LoadDatasets_modules/` are clear in function but use different naming conventions. Avoid renaming them piecemeal because root/catalog Snakefiles, stage entrypoints, tests, profiles, CI path filters, and documentation reference these paths. A future change can normalize names with one tested migration.
11. **Keep root-level files limited to project entry points and metadata.** Workflow diagrams and validation reports are supporting documentation assets and belong under `docs/`; generated data, indexes, and run outputs should remain outside version control.
12. **Replace stale baseline-only findings with a current audit.** The prior engineering audit described defects that have since been resolved (synthetic target BLAST rows, incorrect CDS extraction, lack of tests, and workflow discovery limitations). Historical details should be identified as historical, not presented as current status.
13. **Interpret the completed performance benchmark conservatively.** The 1/5/20-family four-core matrix now has nine successful replicates and durable raw/summary evidence. Hosted-runner CPU models and asset-cache state varied, so report descriptive medians/ranges and do not infer hardware-normalized or portable scaling.

## Installation and validation assessment

The setup script bootstraps Miniforge if needed, supports custom environment/prefix variables, installs the main Conda environment and external assets, validates Python imports and required executables, parses the workflow, and creates rule-level environments. It does not edit shell startup files. Pfam 39.0 is checksum-verified; FlashFry and MCScanX are version-pinned but lack a supplied checksum manifest in the installer.

The fast test suite uses synthetic offline fixtures and covers configuration validation, parsers, CDS reconstruction, identifiers, provenance, archive safety, scientific QC, and workflow wiring. Linux/macOS installation checks cover setup on platform runners. The manually triggered real-data workflow is the necessary next evidence layer for publication.

## Snapshot test status

On the reviewed main commit `324c3f4`, GitHub Actions reported success for:

- Fast validation.
- Offline regression and CI.
- Linux installation.
- macOS installation.
- CodeQL scan.

At that snapshot, fast and offline workflows duplicated substantial test work. These are CI results, not a claim that this review locally ran the full pipeline. The real-data integration workflow was not part of the automatically triggered checks examined here.

## Publication-readiness decision

**This historical readiness decision is superseded.** The real two-species study, CDS/NCBI comparison, OrthoDB pilot evaluation and controlled benchmark have since been completed and integrated into a journal-neutral research article. Current remaining work is tracked in [Issue #85](https://github.com/natlee-the-anteel/reactrv1.0/issues/85), [Issue #91](https://github.com/natlee-the-anteel/reactrv1.0/issues/91) and [Issue #93](https://github.com/natlee-the-anteel/reactrv1.0/issues/93). A final container digest, complete license review, DOI-record/archive correspondence, software-version discrepancies and author/journal decisions remain open. The maintainer has chosen not to commission an independent audit; no independent audit is claimed. See [release and citation guidance](release_and_citation.md) and [benchmark methodology](benchmarks.md).
