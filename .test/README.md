# Catalog smoke test

The catalog requests a rulegraph with this directory as the working directory.
The local config mirrors the root compatibility config so parsing uses the
same defaults without downloading reference data or running external tools.

```bash
snakemake -s workflow/Snakefile -c 1 -d .test --forceall --rulegraph
```

This is a parse/rulegraph smoke test, not a full biological validation or
benchmark. A complete run requires network access, NCBI data, indexes, and
external tools described in the installation guide.
