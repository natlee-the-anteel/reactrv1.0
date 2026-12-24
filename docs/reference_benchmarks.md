# Reference benchmark dataset selection

## Selected resource

The initial independent gene-family reference is **OrthoDB v11.0 (November 2022)**. It provides hierarchical orthologous groups, taxon-restricted retrieval, and documented evolutionary relationships. The v11 publication states that its data are distributed under **CC BY 3.0**. Cite Kuznetsov et al., *Nucleic Acids Research* 51(D1):D445-D451 (2023), DOI: 10.1093/nar/gkac996.

- Versioned API: https://data.orthodb.org/v11/ (never use the moving `/current/` endpoint)
- User guide: https://www.ezlab.org/orthodb_v11_userguide.html
- Publication: https://doi.org/10.1093/nar/gkac996
- License: CC BY 3.0; retain attribution and citation with redistributed data.
- Retrieval date recorded for this selection: 2026-12-20.

## Plant pilot species and assemblies

| Species | NCBI Taxonomy ID | Assembly |
|---|---:|---|
| *Arabidopsis thaliana* | 3702 | GCF_000001735.4 (TAIR10) |
| *Oryza sativa* subsp. *japonica* | 39947 | GCF_001433935.1 (IRGSP-1.0) |

These accessions identify the REACTR genome contexts. OrthoDB membership is taxon-scoped and is not guaranteed to represent either exact assembly release. Assembly-specific identifiers therefore require explicit alias mappings; unresolved mappings must remain visible.

**Frozen pilot status:** a checksum-pinned v11 subset is now committed under `study/data/processed/`. The provenance report records 8,559 candidate groups from the API search, 26 groups checked in detail, and 20 qualifying groups selected; six checked groups were excluded for incomplete/ambiguous mappings, and 8,533 candidates remain unexamined. The 20 groups were selected lexicographically, so this is a deterministic pilot subset, not a random or exhaustive sample. Exact output file hashes and API response provenance are recorded in `study/data/processed/orthodb_provenance.json` and `benchmarks/reference/manifest.json`.

## Retrieval and provenance

OrthoDB v11 supports tab-delimited retrieval at `https://data.orthodb.org/v11/tab?id=<ORTHOLOG_GROUP_ID>&species=<TAXID>`. Select ortholog groups at the appropriate taxonomic level and retain membership for the two taxa. Record each exact source URL, retrieval timestamp, release, taxids, selection rationale, file size, and SHA-256 in `benchmarks/reference/manifest.json`. The comparator requires an expected SHA-256 and refuses mismatches. Do not use the mutable `current` endpoint.

The frozen group table, audited member-to-NCBI mapping table, representative query reference, and 20-sequence query FASTA are listed with byte counts and SHA-256 values in `benchmarks/reference/manifest.json`. They are a compact, selected export rather than a full OrthoDB bulk archive. Synthetic fixtures still test software behavior only and are not biological evidence.

## Matching and metrics

Input TSVs require `gene_id` and `family_id` columns.

1. Gene IDs match exactly after optional explicit `alias` → `canonical_id` mappings. No fuzzy matching or implicit version stripping.
2. Isoforms are preserved by default. Optional collapsing requires an explicit user-supplied regex and is recorded in the JSON.
3. Family IDs match exactly. One-to-many membership is retained as multiple unique (gene, family) pairs.
4. Multiple family memberships for a gene are retained as distinct pairs. Conflicting alias definitions are rejected rather than silently resolved.
5. Micro precision = TP/(TP+FP), recall = TP/(TP+FN), and F1 is the harmonic mean. Empty denominators are JSON null.
6. The report includes denominators, exclusions, false-positive and false-negative pairs, input paths, matching rules, limitations, and the verified reference checksum.

Run:

```bash
python bin/compare_reference.py --predictions predictions.tsv \
  --reference reference.tsv --reference-sha256 <EXPECTED_SHA256> \
  --output reference-comparison.json
```

Optional inputs: `--aliases aliases.tsv` and `--isoform-regex '<pattern>'`.

## Interpretation

These metrics quantify agreement with a versioned external orthology resource, not absolute biological truth, experimental function, or proof of orthology. Gene-model differences, taxonomic scope, assembly versions, incomplete annotations, and the reference's own evolutionary inferences constrain interpretation. Review ambiguous and unmatched records before scientific claims.
