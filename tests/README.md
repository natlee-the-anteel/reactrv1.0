# REACTR tests

## Run the tests

From the repository root:

```bash
python -m pip install -r requirements-dev.txt
python -m pytest -q
ruff check --select E4,E7,E9,F bin/config_validation.py tests/test_offline_regressions.py
ruff format --check tests/test_offline_regressions.py
python -c 'import yaml; from pathlib import Path; import sys; sys.path.insert(0, "bin"); from config_validation import validate_user_config; validate_user_config(yaml.safe_load(Path("config.yaml").read_text()))'
```

Pytest discovers tests under `tests/` using the repository-root `pytest.ini`.
The offline CI workflow also runs the tiny Snakemake fixture in
`tests/fixtures/offline/`; it consumes only a checked-in synthetic TSV and writes
one small summary file. It does not invoke NCBI, BLAST, HMMER, or download any
reference data.

## Fixture conventions

- Keep unit-test fixtures small, deterministic, and local. Tests must not download genomes, query NCBI, or depend on external databases.
- Store reusable synthetic files under `tests/fixtures/<topic>/`.
- Use deliberately tiny FASTA, GFF3, BLAST tabular, MCScanX, and Newick examples with expected outputs documented alongside them.
- Include only the sequence features needed by a test; make strand, coordinates, phase, identifiers, and expected sequence explicit.
- Name synthetic records so they cannot be confused with real accessions or production data.
- Do not use a test fixture in a production workflow path.
- Keep licensing/provenance clear if a fixture is derived from a real public dataset. Prefer newly constructed synthetic sequences for unit tests.
- Test both normal and edge cases, including empty input, missing IDs, duplicate IDs, and malformed records where relevant.

## Coverage and limitations

The suite includes deterministic tests for FASTA/GFF3 and CDS reconstruction, BLAST outfmt-6 parsing (including no-hit and malformed-input states), species-scoped identifiers and GFF3 hierarchy, MCScanX/collinearity helpers, configuration validation, provenance, archive safety, and scientific QC. Tests for promoter extraction, annotation database handling, and other workflow wiring guard critical integration assumptions without running external scientific binaries.

These checks validate parsing, transformations, configuration contracts, and small local workflow wiring. They do not establish biological correctness against representative real genomes, validate external tool installations, or replace a full real-data run. The full pipeline remains a separate manually triggered workflow because it downloads reference data and consumes substantial time, disk, and compute resources.
