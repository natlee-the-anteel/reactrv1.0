# Target-side BLAST search

The query-filtering stage runs BLASTP with the submitted query proteins against
the target proteome. The raw BLAST+ outfmt-6 output is retained as an intermediate
file. The pipeline validates the 12 standard columns, numeric fields, and
query/subject identifiers against the corresponding input FASTA files before
using the results.

The target-hit filter retains rows at or below E-value `1e-10` and at or above
15% identity, then selects up to five best (lowest E-value) hits per submitted
query. These selected rows are copied verbatim from BLAST's output into
`output/{query}/blast/target_blastp.tsv`; no synthetic BLAST records are
generated. The selected target-protein sequences are written to
`output/{query}/query.fasta` for downstream base-proteome searches.

An empty BLAST result is valid and yields an empty target-hit TSV and FASTA.
Malformed rows and unknown query or subject IDs stop the workflow with a
line-specific error. This validation checks result integrity, not biological
correctness; no biological search is claimed unless BLASTP actually ran.
