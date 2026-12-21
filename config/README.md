# REACTR configuration

The catalog entry point `workflow/Snakefile` reads `config/config.yaml`.
The historical root `Snakefile` continues to read root `config.yaml`.
Keep the two example configurations synchronized when defaults change.

## Inputs
- `taxon_ids.target` and `taxon_ids.base`: NCBI Taxonomy identifiers.
- `assembly_accessions.target` and `assembly_accessions.base`: optional NCBI
  Assembly accessions; explicit accessions take precedence over taxonomy IDs.
- `queries`: named protein FASTA query families (multiline FASTA strings).

## Optional settings
- `allow_taxon_discovery`: exploratory discovery when no accession is given.
- `isoform_policy`: `preserve` (default) or `longest`.
- `database_versions`: database release identifiers recorded in provenance.
- `thresholds`: BLAST, HMMER, IQ-TREE, MEME, and primer thresholds.
- `resources`: scheduler requests in MiB/minutes, not measured usage.
- `mcscanx`: MCScanX v1.0.0 parameters.

See [user configuration](../docs/user_configuration.md),
[MCScanX parameters](../docs/mcscanx_parameters.md), and
[resource profiles](../docs/resources.md). Optional tool and licensing notes
are in [optional tools](../docs/optional_tools_and_licenses.md).

Validate the catalog config from the repository root:

```bash
python -c 'import yaml; from pathlib import Path; import sys; sys.path.insert(0, "bin"); from config_validation import validate_user_config; validate_user_config(yaml.safe_load(Path("config/config.yaml").read_text()))'
snakemake -s workflow/Snakefile --dry-run
```

A full run downloads public NCBI datasets and builds local indexes; ensure
network access and sufficient disk space.
