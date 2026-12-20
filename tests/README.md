# REACTR tests

## Run the tests

From the repository root:

```bash
python -m pip install -r requirements-dev.txt
python -m pytest
```

Pytest discovers tests under `tests/` using the repository-root `pytest.ini`.

## Fixture conventions

- Keep unit-test fixtures small, deterministic, and local. Tests must not download genomes, query NCBI, or depend on external databases.
- Store reusable synthetic files under `tests/fixtures/<topic>/`.
- Use deliberately tiny FASTA, GFF3, BLAST tabular, MCScanX, and Newick examples with expected outputs documented alongside them.
- Include only the sequence features needed by a test; make strand, coordinates, phase, identifiers, and expected sequence explicit.
- Name synthetic records so they cannot be confused with real accessions or production data.
- Do not use a test fixture in a production workflow path.
- Keep licensing/provenance clear if a fixture is derived from a real public dataset. Prefer newly constructed synthetic sequences for unit tests.
- Test both normal and edge cases, including empty input, missing IDs, duplicate IDs, and malformed records where relevant.

## Current baseline

The initial smoke test checks only that core workflow entry points and configuration files are present. It is an infrastructure check, not evidence that biological algorithms are correct. Scientific tests are added with the issues that fix each behavior. `test_cds_reconstruction.py` uses synthetic GFF3/FASTA fixtures to verify both strands, transcript exon order, translation, phase handling, multi-ID records, and missing sequence-ID failures.
