# OrthoDB v11 case-study reference

The primary study uses **OrthoDB v11.0** at the Viridiplantae orthology level
(NCBI taxon 33090), using the versioned API base
https://data.orthodb.org/v11/. Do not use the moving /current/ endpoint or
silently substitute a newer release.

## Fixed study species and assemblies

- *Arabidopsis thaliana*, NCBI taxon 3702, RefSeq GCF_000001735.4 (TAIR10.1),
  base/reference species.
- *Oryza sativa* subsp. *japonica*, NCBI taxon 39947, RefSeq
  GCF_001433935.1 (IRGSP-1.0), target species.

The NCBI protein FASTAs must be retrieved from the assembly freeze documented
in study/manifests/datasets.yaml and checked against its SHA-256 values before
they are passed to the OrthoDB freezer.

## Run

After the NCBI freeze manifests are present, run from the repository root:

\`\`\`bash
python study/scripts/freeze_orthodb_v11.py \\
  --arabidopsis-proteins study/data/raw/arabidopsis/package/ncbi_dataset/data/GCF_000001735.4/protein.faa \\
  --rice-proteins study/data/raw/rice/package/ncbi_dataset/data/GCF_001433935.1/protein.faa
\`\`\`

The script paginates /search using level=33090, species=3702,39947, skip and
take. Each candidate group is checked through /orthologs and its corresponding
/fasta records. API requests and raw responses are cached below
study/data/raw/orthodb_v11/ for restartable retrieval; the cache directory is
ignored by Git. The generated compact provenance file lists every exact URL,
parameter set, cache/fetch state, byte size, and SHA-256.

The OrthoDB v11 user guide documents a one-request-per-second limit for /fasta
and /tab. The freezer defaults to 1.1 seconds between fresh /fasta requests,
and retries rate-limit/transient errors with bounded backoff.

## Mapping and selection policy

- /orthologs membership defines the eligible OrthoDB gene IDs. A sequence
  returned by /fasta but not listed by /orthologs is recorded as an exception
  and is never allowed to qualify a group.
- Protein mapping uses exact normalized amino-acid sequence SHA-256 and
  sequence equality against the frozen NCBI proteome. No gene-symbol,
  description, substring, or fuzzy matching is used.
- Duplicate IDs in /orthologs, duplicate member IDs in /fasta, absent FASTA
  members, extra FASTA records, unrecognized records, unmatched proteins,
  ambiguous exact matches, and incomplete sequences remain explicit records.
  They are not silently resolved or counted as correct.
- A group qualifies only when at least one member from each study species has
  a complete sequence and a unique exact match to the corresponding frozen
  NCBI protein set.
- Up to 20 qualifying groups are selected by lexical OrthoDB group ID.
  Within each group, choose the longest complete uniquely mapped Arabidopsis
  sequence; break ties by stable NCBI accession. If fewer than 20 qualify,
  retain what exists. If fewer than 10 qualify, report the observed shortfall;
  do not force mappings or replace groups.

## Outputs

The compact outputs under study/data/processed/ are:

- orthodb_groups.tsv: all candidate groups, member counts, mapping totals,
  qualification and exclusions.
- orthodb_gene_map.tsv: per-member mapping statuses and exceptions.
- orthodb_reference.tsv: one selected Arabidopsis representative per group.
- query_families.fasta: selected representative proteins for the REACTR run.
- orthodb_provenance.json: fixed release, input proteome checksums, pagination,
  exact API requests, raw-response and generated-output checksums.

The raw API response files are preserved under study/data/raw/orthodb_v11/
outside Git. After the compact provenance is committed to main,
.github/workflows/archive-orthodb-v11-raw.yml re-fetches every exact URL
recorded in orthodb_provenance.json, including all paginated search pages
and all /orthologs and /fasta requests. It requires response byte counts and
SHA-256 values to match the original freeze record before publishing the raw
response bundle, compact tables, verification report and an internal
SHA256SUMS file as a durable GitHub Release. The workflow can also be manually
dispatched. A retrieval or checksum mismatch fails closed and does not
publish a replacement archive.

Synthetic fixtures test parser/mapping behavior only and are not biological
evidence.
## Source

OrthoDB v11 API user guide:
https://www.ezlab.org/orthodb_v11_userguide.html

Kuznetsov D, Tegenfeldt F, Manni M, et al. OrthoDB v11: annotation of orthologs
in the widest sampling of organismal diversity. Nucleic Acids Research.
2023;51(D1):D445–D451. doi:10.1093/nar/gkac996.
