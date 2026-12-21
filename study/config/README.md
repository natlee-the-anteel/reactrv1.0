# Fixed Arabidopsis–rice study configuration

Issue #69's concrete configuration is generated from the frozen biological
inputs rather than checked in with placeholder sequences. NCBI archives,
extracted datasets, and OrthoDB-derived query FASTA are data products and are
not fabricated or substituted when unavailable.

After completing the NCBI and OrthoDB freezes (issues #67 and #68), run from
the repository root:

```bash
python study/scripts/prepare_study_config.py
```

This writes:

- `study/config/reactr.yaml`: a complete REACTR config derived from
  `config/config.yaml`, with base Arabidopsis GCF_000001735.4 (taxid 3702),
  target rice GCF_001433935.1 (taxid 39947), discovery disabled, the frozen
  OrthoDB v11 query families, and the repository's existing thresholds and
  `preserve` isoform policy.
- `study/manifests/run_manifest.yaml`: workflow commit, config SHA-256,
  frozen input checksums, tool versions, exact preflight commands, and study
  selectors.

The command invokes the same `validate_user_config` function used by the
workflow and fails closed if any frozen input is missing, a family identifier
is duplicated, or more than 20 query families are supplied. To also execute
the workflow DAG preflight:

```bash
python study/scripts/prepare_study_config.py --run-dry-run
```

The dry-run command is `snakemake -s workflow/Snakefile --configfile
study/config/reactr.yaml --dry-run`. It is a DAG/preflight check, not a full
biological workflow execution. Review the generated manifest and retain it
alongside the archived source datasets.
