# Run provenance manifest

Each downloaded species group should retain a `provenance_manifest.json` next to its genome and proteome outputs. Schema version 1.0.0 records the resolved taxid/accession, SHA-256 and byte size of available primary inputs, Python/platform/Snakemake/NCBI Datasets versions, database release identifiers supplied by configuration, workflow Git SHA, and a redacted configuration snapshot.

Publication runs should set `assembly_accessions` explicitly. Taxon-only discovery is opt-in with `allow_taxon_discovery: true`; it must never be a silent fallback. The manifest's `generated_at` field is intentionally time-varying; other fields are deterministic for identical inputs and environment. Keys containing TOKEN, PASSWORD, SECRET, API_KEY, PRIVATE_KEY, or CREDENTIAL are redacted recursively.

The helper is offline-testable with fixed fixture files: `pytest -q tests/test_run_provenance.py`. A manifest is an audit record, not proof that an external database is immutable; pin database releases when available.
