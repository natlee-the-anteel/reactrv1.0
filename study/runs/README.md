# Full two-species workflow execution

Issue #70 requires a real run from the pinned study inputs, not synthetic
fixtures. Run from the repository root after issues #67–#69 have supplied the
NCBI assembly freeze, OrthoDB v11 query/provenance outputs, and generated
study configuration inputs:

```bash
python study/scripts/execute_full_study.py --cores 4
```

The runner:

1. Exports the Python environment and records runtime/tool versions.
2. Runs `bin/validate_reactr.py --profile quick` first and preserves its report.
3. Fails closed if either assembly manifest/checksum set or OrthoDB query FASTA
   and provenance is absent.
4. Generates the pinned study config with the issue #69 generator.
5. Executes a Snakemake dry-run before starting biological work.
6. Runs once in a clean, timestamped `study/runs/full/` work directory using
   four cores by default, preserving stdout/stderr and a JSON run manifest.
7. Records exact blockers and a resume command if a stage fails. It does not
   change scientific parameters, substitute accessions, or retry automatically.

Large run outputs and logs are intentionally ignored by Git and should be
archived with the compact manifest. A non-zero result is not evidence of
biological failure; inspect the recorded stage, exit code, and logs. Only a
completed Snakemake invocation is reported as completed.

The runner writes `study/runs/full/<UTC timestamp>/run_manifest.json`,
`logs/`, `environment/`, and `reproduction.txt`. Quick validation reports
are written under `study/results/quick-validation/`.
