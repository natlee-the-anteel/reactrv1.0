# Automated validation

REACTR provides a deterministic offline quick profile for routine development and CI.

## Prerequisites

Use Python 3.12 and install the pinned development dependencies:

    python -m pip install -r dev/requirements-dev.txt

The quick profile uses pytest, PyYAML, Ruff, and Snakemake. It does not invoke the production bioinformatics tools, download NCBI data, or require Pfam or other large databases.

## Run

From the repository root:

    python bin/validate_reactr.py --profile quick

The command runs Python syntax compilation, focused lint/format checks, the existing pytest suite, validation of both tracked configuration files, the Snakemake catalog rulegraph, and two small deterministic workflow fixtures. The fixture outputs are checked for basic integrity.

## Reports

Every invocation creates a unique timestamp/identifier directory under validation-results/ (or under the base supplied with --output-dir). Existing runs are not overwritten. Each run contains:

- validation_report.json — machine-readable report with schema version, overall status, per-check status and duration, tool versions, Python/platform metadata, commit/branch/working-tree state, configuration SHA-256, and validation scope.
- validation_report.md — human-readable summary and check table.
- validation_results.tsv — tab-separated per-check results for spreadsheet or downstream analysis.
- validation.log — timestamped execution log.
- Individual command logs — captured stdout/stderr for commands, including failures and timeouts.

Example:

    validation-results/
      20261220T120000Z-a1b2c3d4/
        validation_report.json
        validation_report.md
        validation_results.tsv
        validation.log
        pytest_suite.log
        ...

The exact run identifier and check logs vary. CI uploads the entire validation-results directory as a workflow artifact, including when the job fails.

## Status semantics and exit codes

- PASS: the check ran and passed.
- FAIL: the check ran and failed, a required dependency was unavailable, or it timed out.
- WARN: the check ran with a non-fatal concern.
- SKIP: the check was intentionally not run; the report records why.

A required FAIL or required SKIP makes the overall result FAIL. An optional SKIP is visible and does not become a pass. The command exits 0 only when all required checks pass; otherwise it exits 1. Reports and logs are written before returning.

## Scope and limitations

The quick profile tests software behavior, configuration contracts, Snakemake workflow parsing, deterministic fixture execution, and expected fixture output structure. It is intentionally offline and suitable for a clean checkout with development dependencies installed.

It does not validate biological correctness, agreement with independent biological reference datasets, real-genome performance, external database contents, NCBI download behavior, or the complete production pipeline. Those require separate scientific benchmarking and real-data integration work. A passing quick profile must not be described as biological validation.

The runner's JSON report structure is versioned. The lightweight report validator rejects malformed top-level structures and check records; it is not a substitute for a general-purpose JSON Schema validator.
