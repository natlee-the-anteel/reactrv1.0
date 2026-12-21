# GFF3 hierarchy and isoform handling

The data-loading workflow preserves the complete downloaded proteome. GFF3
processing resolves CDS-to-RNA-to-gene relationships instead of assuming that
an NCBI CDS feature directly points to a gene.

Protein IDs are matched across `protein_id`, `ProteinId`, `protein_accession`,
and supported protein `Dbxref` values. Transcript features include `mRNA`,
`transcript`, `ncRNA`, `lncRNA`, `rRNA`, `tRNA`, and common RNA subtypes.
When a CDS has no local protein ID, it inherits protein IDs from its transcript
feature. CDS features with conflicting gene parents fail explicitly instead of
silently assigning a protein to the wrong locus.

Set `isoform_policy` in `config.yaml`:

- `preserve` (default): keep every protein record and use its remapped protein
  accession in MCScanX-facing FASTA/GFF coordinates.
- `longest`: keep one representative protein per gene in MCScanX-facing inputs.
  The longest protein sequence is selected; protein accession provides a
  deterministic tie-breaker.

Both policies emit `data/mcscanx/<group>.isoform_map.tsv`. The table records
the species, original and transformed gene/protein/transcript IDs, policy,
selection status, rank, and sequence length. This table is reversible through
the corresponding species mapping and is an audit record, not an instruction
to discard any copy of the original proteome.

Use `preserve` for analyses that need every isoform. Use `longest` only at
stages that require a one-record-per-gene representation and review the
scientific implications of the resulting representative set.
