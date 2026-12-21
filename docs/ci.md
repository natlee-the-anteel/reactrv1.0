# GitHub Actions CI

REACTR uses one deterministic validation workflow plus separate platform-installation and full-data integration workflows.

## Fast validation

The `Fast validation` workflow runs on pushes and pull requests targeting `main`, and can be started manually. It installs the pinned development dependencies, verifies the supported Snakemake version, and runs the same documented command used locally:

```bash
python bin/validate_reactr.py --profile quick
```

The runner executes focused lint/format checks, Python syntax compilation, the complete pytest suite, both production configuration checks, the Workflow Catalog rulegraph, and two deterministic local Snakemake fixtures. It captures per-command logs and writes JSON and Markdown reports. CI uploads the complete `validation-results/` directory as an artifact even when validation fails.

The fixtures do not contact NCBI, download reference data, or run large scientific databases. This is code-level and workflow-structure validation, not a biological accuracy assessment.

## Installation checks

The Linux and macOS installation workflows exercise the installer and required runtime/external assets on their respective platforms.

## Real-data integration

`Test Linux Full Pipeline` is intentionally `workflow_dispatch` only. It downloads NCBI reference data and executes the dataset-preparation and analysis stages; it is not part of pull-request CI because of its runtime, storage, and compute requirements.

## Interpretation

A passing quick-validation workflow establishes that the tested parsers, transformations, configuration checks, fixtures, and catalog rulegraph pass on the CI runner. It does not establish that NCBI access, external tools on every platform, large-genome resource use, or biological results have been independently validated. Those require representative end-to-end runs and study-specific scientific evaluation.

See [automated validation](automated_validation.md) for the report format and PASS/FAIL/WARN/SKIP semantics.
