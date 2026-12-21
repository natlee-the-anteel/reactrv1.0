# Troubleshooting

## Configuration validation fails
Check that target/base taxonomy IDs are integers, query families contain
valid multiline FASTA, explicit accessions are valid, and numeric thresholds
and resources use documented units. Validate using the command in
[config/README.md](../config/README.md).

## Snakemake cannot find an input
Run `snakemake -s workflow/Snakefile --dry-run` from the repository root. Complete dataset
preparation before invoking the main analysis stage separately. Prefer the
root `Snakefile` for the combined DAG.

## An executable or database is missing
Activate `reactr` and rerun `bash setup.sh` to repeat dependency checks.
Confirm optional tools/databases are licensed and installed before enabling
their module. DeepLoc2 requires a separate academic license.

## Memory, disk, or scheduler failures
Reduce concurrency and inspect resource requests in `config.yaml`. Requests
are not measured usage; collect scheduler accounting for the actual workload.

## Empty search or downstream outputs
A no-hit or skipped status differs from tool failure. Inspect query-scoped
status files and Snakemake logs, confirm inputs/database versions, and consult
[target BLAST](target_blast.md), [CDS reconstruction](cds_reconstruction.md),
and [isoform handling](isoform_handling.md).
