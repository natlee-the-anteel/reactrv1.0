# Frozen OrthoDB v11 case-study outputs

This directory contains compact outputs generated from the fixed OrthoDB v11
and accession-pinned NCBI protein inputs. Do not edit these outputs manually.
Regenerate them with the scripts and exact versioned inputs described in
[study/orthodb_v11.md](../../orthodb_v11.md).

## Files

- \`orthodb_groups.tsv\`: every candidate group checked, with member counts,
  exact mapping totals, explicit exceptions, qualification, and exclusions.
- \`orthodb_gene_map.tsv\`: one row for each expected OrthoDB member and each
  additional/duplicate FASTA record, including mapping status and reason.
- \`orthodb_reference.tsv\`: the selected Arabidopsis representative per group.
- \`query_families.fasta\`: exact representative protein sequences used as the
  query families for the REACTR run.
- \`orthodb_provenance.json\`: API release/level, exact source URLs and
  parameters, pagination, input proteome sizes/checksums, raw response
  checksums, output checksums, and selected group IDs.

Large raw API responses are kept outside Git under the ignored
\`study/data/raw/orthodb_v11/\` directory. The CI run attaches a 90-day raw
response archive for review; the final publication/archive task must preserve
the raw response bundle durably alongside the compact outputs and checksums.
