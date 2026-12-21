# Run provenance manifest

Each downloaded species group retains two records beside its genome and proteome outputs:

- `download_provenance.json` is written immediately after extraction and before cleanup. It records download start/completion timestamps, the requested and NCBI-resolved assembly accessions, taxid, the downloaded ZIP's SHA-256/byte size, checksums and byte sizes for extracted bundle assets, and the NCBI `data_report.json` metadata when supplied by the bundle.
- `provenance_manifest.json` is generated from the retained primary genome, protein, and annotation files. Schema version 1.0.0 records their SHA-256 checksums and byte sizes, resolved assembly metadata, download provenance, Python/platform/Snakemake/NCBI Datasets versions, configured database release identifiers, workflow Git SHA, and a redacted configuration snapshot.

Publication runs should set `assembly_accessions` explicitly. Taxon-only discovery is rejected unless `allow_taxon_discovery: true` is set; when discovery is enabled, NCBI must report exactly one assembly accession or the run fails and asks for an explicit accession; ambiguous discovery is never silently resolved. The download record is persisted before temporary bundle files are deleted.

The `generated_at`, `download_started_at`, and `download_completed_at` timestamps are intentionally time-varying. Checksums, resolved accessions, configuration, software versions, and other provenance fields remain stable for identical inputs and environments. Configuration keys containing TOKEN, PASSWORD, SECRET, API_KEY, PRIVATE_KEY, CREDENTIAL, AUTHORIZATION, ACCESS_KEY, or CLIENT_SECRET are redacted recursively.

Offline tests use fixed local fixtures: `pytest -q tests/test_run_provenance.py tests/test_config_validation.py`. A manifest is an audit record, not proof that an external database is immutable; pin database releases when available.
