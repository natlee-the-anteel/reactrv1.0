# Contributing

## Development setup
1. Fork and clone the repository.
2. Follow [installation](docs/installation.md).
3. Install development dependencies with `python -m pip install -r dev/requirements-dev.txt`.
4. Run `bash -n setup.sh scripts/setup.sh` and `python -m pytest -q`.

## Workflow changes
- Keep root `config.yaml`, `config/config.yaml`, and the schema synchronized.
- Preserve the root `Snakefile` and stage-specific entry points, or document
  a migration.
- Add deterministic, network-independent tests for parsers and transformations.
- Do not add fabricated benchmark, accuracy, or validation values.
- Record external tool/database versions and input provenance.

## Pull requests
Describe motivation, user-visible behavior, tests run, and external
dependencies. Use synthetic fixtures or document fixture provenance/licensing.
Do not commit downloaded genomes, generated indexes, or large result folders.
