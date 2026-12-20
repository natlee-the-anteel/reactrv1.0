# CDS reconstruction and sequence semantics

## What the workflow emits

REACTR's genome/GFF3 loader emits **spliced CDS DNA sequences**, not full-length mRNA transcripts. The FASTA records contain the coding segments annotated by GFF3 and do not include untranslated regions (UTRs). The files and workflow rules are named accordingly:

- Dataset-level sequences: `data/genome/{group}/cds_sequences.fasta`.
- Domain-selected sequences: `output/{query}/domain_sorted/cds/{domain}/cds.fasta`.

This intentionally changes the old `mrna.fasta` artifact names. Existing generated files are not renamed or migrated automatically; rerun `scripts/LoadDatasets.smk` and the affected main-workflow rules after updating.

## Reconstruction rules

The shared implementation is `scripts/cds_reconstruction.py`. The dataset-level `extract_group_cds` rule and the target/base CDS extraction rules call this implementation. Dataset-level CDS reconstruction is a separate rule that depends on the downloaded genome and GFF3, so regenerating a missing CDS FASTA does not trigger a new NCBI download.

1. GFF3 coordinates are interpreted as 1-based inclusive.
2. CDS features are ordered in transcript 5′→3′ direction: increasing coordinates on the positive strand and decreasing coordinates on the negative strand.
3. Each negative-strand genomic fragment is reverse-complemented independently before fragments are concatenated. Reversing the whole concatenated sequence after ascending-coordinate concatenation is not equivalent for a multi-exon negative-strand CDS.
4. GFF3 phase is interpreted relative to the feature's transcript-oriented 5′ end. For a negative-strand feature this is its high-coordinate end.
5. The first feature's phase is removed from the 5′ end of the reconstructed sequence so a partial leading codon is not translated as a complete codon. Phase bases on later features are **not** discarded: those bases can complete a codon that began in the preceding CDS feature.
6. Each subsequent feature's phase is checked against the cumulative coding length after accounting for the initial phase. An inconsistent phase chain raises an error with the CDS identifier and source GFF3 line.
7. A CDS feature whose sequence ID is absent from the genome FASTA raises an error. It is not silently skipped, since doing so would create incomplete CDS records without warning.

The helper preserves protein IDs when present. If a CDS feature has no `protein_id`, its `Parent` transcript ID(s) are used as FASTA identifiers. Features with multiple protein IDs or multiple Parent IDs are associated with each identifier; this behavior is covered by synthetic tests.

## Biological implications and limitations

- Correct negative-strand exon order changes the reconstructed sequence for affected multi-exon genes. Downstream protein translation, codon alignment, and Ka/Ks inputs can therefore change; results from old `mrna.fasta`/CDS files should not be compared as though the inputs were equivalent.
- Domain-selected sequences passed to GMAP, primer design, and FlashFry remain CDS-derived sequences. They are not full transcript models and do not cover UTRs or noncoding exons.
- Primers designed on a spliced CDS sequence can span exon junctions. The later genomic primer-search step should be used to check genomic binding; a primer spanning a junction may not behave like a conventional genomic-DNA primer.
- Phase consistency is enforced strictly. If a source GFF3 contains inconsistent or incomplete phase annotations, reconstruction stops rather than silently outputting a potentially incorrect coding sequence. Inspect the source annotation before relaxing this check.
- The workflow emits one record per protein identifier where supplied. It does not yet implement a policy for selecting a canonical isoform or collapsing biologically distinct isoforms; that remains part of the separate GFF3 hierarchy/isoform issue.

## Validation

`tests/test_cds_reconstruction.py` uses small offline synthetic FASTA/GFF3 fixtures. It checks positive- and negative-strand multi-exon sequence order, expected translated peptides, initial and internal phase handling, inconsistent phase rejection, multiple IDs/transcripts, and missing genome sequence IDs. The tests do not download public assemblies or require external bioinformatics executables.
