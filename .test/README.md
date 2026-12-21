# Catalog smoke test

The catalog requests a rulegraph with `.test` as its working directory.
The `workflow/Snakefile` entry point loads the catalog config in
`config/config.yaml` and does not download reference data when generating a
rulegraph.

```bash
snakemake -s workflow/Snakefile -c 1 -d .test --forceall --rulegraph
```

A separate deterministic execution fixture uses only two synthetic sequence
records and no external binaries or network access:

```bash
snakemake -s .test/fixture/Snakefile -c 1 -d .test/fixture --forceall
cat .test/fixture/results/summary.txt
# records=2
```

These are structural/offline smoke tests, not full biological validation or
benchmarks. A complete run requires network access, NCBI data, indexes, and
external tools described in the installation guide.
