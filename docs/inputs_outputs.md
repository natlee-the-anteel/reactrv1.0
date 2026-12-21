# Input and output specifications

## Inputs
- NCBI Taxonomy identifiers and optional explicit NCBI Assembly accessions for
  target and base organisms.
- One or more named protein FASTA query families in `queries`.
- Network access for NCBI datasets and external assets provisioned by setup.
- Optional thresholds, database versions, resources, isoform policy, and
  phylogeny settings. See [configuration](../config/README.md).

## Principal outputs
- `data/genome/{group}/`: downloaded genome/annotation, processed annotation,
  CDS, indexes, and per-assembly provenance.
- `data/proteome/{group}/`: downloaded/prepared protein FASTA and search DBs.
- `data/genome/{group}/download_provenance.json`: source bundle/accession
  details and downloaded asset checksums.
- `data/genome/{group}/provenance_manifest.json`: schema-versioned assembly,
  input checksum/size, software, database, workflow revision, and redacted
  configuration metadata.
- `output/{query}/`: query-scoped search, domain, alignment, phylogeny,
  annotation, visualization, primer, and other enabled analysis outputs.

Output names and optional-stage availability depend on configuration and
installed tools. Inspect status files and logs before interpreting absent
optional artifacts as biological negatives.
