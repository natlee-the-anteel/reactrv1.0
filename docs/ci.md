# GitHub Actions CI

REACTR separates fast deterministic validation from resource-intensive integration checks.

## Offline regression CI

`Offline regression and CI` runs on pushes and pull requests targeting `main`, and can be started manually. It installs the small development dependency set, checks shell syntax, validates `config.yaml`, runs Ruff lint and formatting checks, executes the pytest regression suite, and runs a tiny fixture-based Snakemake workflow. The fixture uses only `tests/fixtures/offline/sequences.tsv`; no network calls, NCBI downloads, large databases, or external bioinformatics executables are required. Test logs and JUnit results are uploaded even when a preceding step fails.

The pytest suite covers deterministic parser and transformation behavior, including sequence/GFF3/CDS handling, identifiers, BLAST tabular no-hit and error states, collinearity helpers, configuration, provenance, and scientific QC. Workflow-source assertions cover integration wiring that cannot be exercised without the external tools.

## Installation checks

The Linux and macOS installation workflows run when `setup.sh`, `environment.yaml`, or the corresponding installation workflow changes. They also run weekly and can be started manually. These jobs retain platform-specific installation and executable checks.

## Real-data integration

`Test Linux Full Pipeline` is intentionally `workflow_dispatch` only. It downloads real reference data and executes the dataset-loading and analysis pipelines, so it is not part of pull-request CI. It has a five-hour timeout and uploads output diagnostics.

## Interpretation

A passing offline workflow means the checked-in deterministic tests and the tiny local Snakemake graph pass. It is not evidence that NCBI access, large databases, external executables, full-scale resource usage, or biological conclusions have been validated.
