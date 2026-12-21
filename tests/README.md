# REACTR tests

## Run the checks

Use the same Snakemake version as the supported runtime:

```bash
python -m pip install -r dev/requirements-dev.txt
bash -n setup.sh scripts/setup.sh
ruff check --select E4,E7,E9,F bin/config_validation.py tests/test_offline_regressions.py
ruff format --check tests/test_offline_regressions.py
python -m pytest -q
```

`dev/requirements-dev.txt` pins Snakemake to the same version as `workflow/envs/controller.yaml`. The CI workflow checks this explicitly, validates both production configuration copies, generates the Workflow Catalog rulegraph, and executes both tiny local Snakemake fixtures.

## One-command validation

Run the complete offline quick profile from the repository root with `python bin/validate_reactr.py --profile quick`. It runs the suite, config checks, Snakemake rulegraph generation, and deterministic fixtures, then writes JSON/Markdown reports and logs to a unique directory under `validation-results/`. See `docs/automated_validation.md` for report semantics and scope.

## Fixture conventions

- Keep unit-test fixtures small, deterministic, and local. Tests must not download genomes, query NCBI, or depend on external databases.
- Store reusable synthetic files under `tests/fixtures/<topic>/`.
- Use deliberately tiny FASTA, GFF3, BLAST tabular, MCScanX, and Newick examples with expected outputs documented alongside them.
- Include only the sequence features needed by a test; make strand, coordinates, phase, identifiers, and expected sequence explicit.
- Name synthetic records so they cannot be confused with real accessions or production data.
- Do not use a test fixture in a production workflow path.
- Keep licensing/provenance clear if a fixture is derived from a real public dataset. Prefer newly constructed synthetic sequences for unit tests.
- Test normal and edge cases, including empty input, missing IDs, duplicate IDs, malformed records, and explicit failure states where relevant.

## Coverage and limitations

The suite includes deterministic tests for FASTA/GFF3 and CDS reconstruction, BLAST outfmt-6 parsing (including no-hit and malformed-input states), species-scoped identifiers and GFF3 hierarchy, MCScanX/collinearity helpers, configuration validation, provenance, archive safety, scientific QC, catalog metadata, and installer wiring. Workflow fixtures check small local DAG behavior without calling NCBI or running the full scientific toolchain.

These checks validate parsing, transformations, configuration contracts, and selected workflow wiring. They do not establish biological correctness against representative real genomes, validate every external tool installation, or replace a full real-data run. The full pipeline remains a separate manually triggered workflow because it downloads reference data and consumes substantial time, disk, and compute resources.


## Independent sequence and mapping references

`python bin/sequence_reference.py` compares predicted transcript/CDS/protein FASTA files with checksum-pinned references and can compare GFF3 protein → transcript → gene mappings plus the reversible identifier map. It writes a JSON summary and `.exceptions.tsv` table. See [sequence reference validation](../docs/sequence_reference_validation.md) for invocation and interpretation. The public Arabidopsis AT1G01010.1 fixture is a short sequence excerpt for comparator/translation smoke tests, not a full genomic reconstruction benchmark. Synthetic tests remain the controls for multi-exon, negative-strand, phase, and mapping edge cases.
