# REACTR configuration

## Which configuration file is used?

- `workflow/Snakefile` (recommended catalog entry point) reads `config/config.yaml`.
- The historical root `Snakefile` reads root `config.yaml`.
- `scripts/LoadDatasets.smk` is a compatibility entry point and reads root `config.yaml`.

The two tracked user configuration files are intentionally identical. Keep them synchronized when changing study inputs or defaults. The catalog example `.test/config.yaml` is a separate test fixture and is not the production run configuration.

## Required inputs

### Target and base assemblies

Provide both `target` and `base` entries in `assembly_accessions` for normal reproducible runs. NCBI Assembly accessions should identify the exact assemblies used. Taxonomy identifiers may also be supplied in `taxon_ids` for provenance and NCBI resolution.

When an explicit accession is not supplied, taxon-based discovery is disabled by default. Set `allow_taxon_discovery: true` only for exploratory runs. NCBI must resolve exactly one assembly for each species; ambiguous results fail and require an explicit accession.

The configuration validator accepts a target/base selector through either an assembly accession or a taxonomy ID, but publication-oriented runs should use explicit assembly accessions.

### Protein query families

`queries` is a non-empty mapping of family names to multiline protein FASTA text. Each family requires at least one FASTA header beginning with `>`. Query names may contain letters, digits, periods, underscores, and hyphens.

## Important options

- `isoform_policy`: `preserve` (default) or `longest`; see [isoform handling](../docs/isoform_handling.md).
- `allow_taxon_discovery`: explicitly enables taxon-only assembly discovery for exploratory runs.
- `database_versions`: release identifiers copied into run provenance.
- `mcscanx`: MCScanX v1.0.0 synteny parameters; see [parameter semantics](../docs/mcscanx_parameters.md).
- `thresholds`: validated BLAST, HMMER, IQ-TREE, MEME, and primer thresholds; see [user configuration](../docs/user_configuration.md).
- `resources`: scheduler requests in MiB/minutes; these are not measured resource requirements.
- `phylogeny`: optional alignment trimming and outgroup controls.

## Validate before running

From the repository root:

```bash
python -c 'import yaml; from pathlib import Path; import sys; sys.path.insert(0, "bin"); from config_validation import validate_user_config; validate_user_config(yaml.safe_load(Path("config/config.yaml").read_text()))'
snakemake -s workflow/Snakefile --dry-run
```

The custom validator runs before expensive workflow rules are scheduled. The discoverable JSON schema is in `workflow/schemas/config.schema.yaml`; it documents the same public configuration contract.

See [installation](../docs/installation.md), [resources](../docs/resources.md), [methods](../docs/methods.md), and [optional software/licensing](../docs/optional_tools_and_licenses.md).
