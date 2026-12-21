# OrthoDB v11 case-study reference

Issue #68 pins OrthoDB v11.0 at the Viridiplantae orthology level (NCBI taxon 33090), using the versioned API at https://data.orthodb.org/v11/. Do not substitute the current release or v12 in the primary analysis.

After issue #67 has been completed and its accession-pinned NCBI protein FASTA files are available, run from the repository root:

```bash
python study/scripts/freeze_orthodb_v11.py \
  --arabidopsis-proteins study/data/raw/arabidopsis/package/ncbi_dataset/data/GCF_000001735.4/protein.faa \
  --rice-proteins study/data/raw/rice/package/ncbi_dataset/data/GCF_001433935.1/protein.faa
```

If the package layout differs, pass the exact accession-specific protein FASTA paths. The script paginates OrthoDB /search, verifies both study taxa through /orthologs, and archives every raw search page, ortholog response, and group FASTA response under study/data/raw/orthodb_v11/. FASTA requests are rate-limited to at least 1.1 seconds apart by default.

Mappings use exact normalized amino-acid sequence SHA-256 equality only. Gene symbols, descriptions, and fuzzy matches are not used. Ambiguous, unmatched, incomplete, missing, and excluded members are retained with reasons. Groups qualify only when both species have at least one complete, uniquely mapped protein. The first 20 qualifying group IDs in lexical order are selected; within each group the longest complete uniquely mapped Arabidopsis protein is chosen, with NCBI accession as a stable tie-break. Fewer than 20 are retained as-is; fewer than 10 trigger a warning.

Outputs under study/data/processed/ are orthodb_groups.tsv, orthodb_gene_map.tsv, orthodb_reference.tsv, query_families.fasta, and orthodb_provenance.json. Provenance records timestamps, endpoints, parameters, pagination, raw-response checksums, output checksums, and selection counts. Offline tests validate parsing only, not biological evidence.

Kuznetsov D, Tegenfeldt F, Manni M, et al. OrthoDB v11: annotation of orthologs in the widest sampling of organismal diversity. Nucleic Acids Research. 2023;51(D1):D445–D451. doi:10.1093/nar/gkac996.
