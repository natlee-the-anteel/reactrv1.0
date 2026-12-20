# Target-side BLAST search

The query-filtering stage first searches the submitted query proteins against the
target proteome and writes the selected target-protein records to
`output/{query}/query.fasta`. The target-side comparison then runs BLASTP with
those selected records as queries against the target proteome database. This is
a genuine target-proteome search; it is not synthetic evidence or a substitute
for a search result.

The target-side BLASTP run uses BLAST+ tabular output format 6, an E-value
threshold of `1e-5`, and at most five target sequences per query. Every
non-empty output row is checked for the 12 standard outfmt-6 columns, numeric
fields, and query/subject identifiers present in the corresponding input FASTA
files. An empty result file is valid and means that no significant hits were
reported. Malformed rows and unknown identifiers stop the workflow with a
line-specific error.

This validation checks data integrity, not biological correctness. The pipeline
does not claim that a biological search was executed unless the BLASTP command
actually ran successfully.
