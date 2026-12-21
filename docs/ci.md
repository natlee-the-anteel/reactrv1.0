# GitHub Actions CI

REACTR uses one deterministic validation workflow plus separate platform-installation and full-data integration workflows.

## Fast validation

`Fast validation` runs on pushes and pull requests targeting `main`, and can be started manually. It:

1. Checks `setup.sh` syntax.
2. Installs the pinned development/test dependencies.
3. Runs focused Ruff lint and formatting checks.
4. Runs the complete pytest regression suite and records JUnit/log diagnostics.
5. Validates the root and catalog configuration contract.
6. Generates the Snakemake Workflow Catalog rulegraph.
7. Executes two tiny deterministic Snakemake fixtures that use only checked-in synthetic inputs.

The fixtures do not contact NCBI, download reference data, or run large scientific databases. This is code-level and workflow-structure validation, not a biological accuracy assessment.

## Installation checks

The Linux and macOS installation workflows run when installation/runtime/workflow files change. They also run weekly and can be started manually. These checks exercise the installer and required runtime/external assets on their respective platforms.

## Real-data integration

`Test Linux Full Pipeline` is intentionally `workflow_dispatch` only. It downloads NCBI reference data and executes the dataset-preparation and analysis stages; it is not part of pull-request CI because of its runtime, storage, and compute requirements.

## Interpretation

A passing fast-validation workflow establishes that the tested parsers, transformations, configuration checks, fixtures, and catalog rulegraph pass on the CI runner. It does not establish that NCBI access, external tools on every platform, large-genome resource use, or biological results have been independently validated. Those require representative end-to-end runs and study-specific scientific evaluation.
