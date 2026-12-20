# CDS reconstruction semantics

REACTR reconstructs coding DNA from GFF3 CDS features and a matching genomic FASTA.
The output is **spliced CDS DNA**, not full-length mRNA: it contains coding features
only and excludes UTRs and non-coding transcript exons.

## Ordering and strand

CDS fragments are ordered in transcript 5' to 3' direction. Positive-strand
features are ordered by ascending genomic coordinate. Negative-strand features
are ordered by descending genomic coordinate and each genomic fragment is
reverse-complemented before concatenation. The resulting sequences therefore
have the same orientation as the corresponding coding transcript.

## GFF3 phase

The Sequence Ontology GFF3 specification defines CDS phase relative to the
strand-specific 5' end of each CDS feature. The first feature's phase marks the
number of leading bases before the first complete codon; REACTR removes that
prefix once from the joined sequence. This makes the output start in a codon
frame while recording the source phase in the FASTA description as
`initial_phase=N`.

Phase bases on **internal** CDS features are retained. They may be the remaining
one or two bases of a codon begun in the preceding feature. Trimming those bases
from every feature would delete split codons and corrupt the sequence. For each
subsequent feature, REACTR compares the reported phase with the phase implied by
the cumulative coding length after the initial 5' prefix. A mismatch is reported
as a runtime warning and the annotated bases are retained. It is not made fatal:
NCBI notes that phase may be inaccurate for CDS with internal frameshifts,
assembly gaps, or other annotation/assembly errors. Pseudogene, frameshift, and
ribosomal-slippage annotations skip the linear phase-continuity check.

The reconstruction fails explicitly when a CDS has invalid coordinates or
phase, references a missing genomic sequence ID, mixes strand values, or spans
multiple genomic sequence IDs. Multi-seqid trans-splicing needs an explicit
ordering contract and is not guessed by sorting unrelated coordinates.

## Identifiers

When available, `protein_id` is used as the FASTA identifier. If it is absent,
each `Parent` transcript identifier is emitted; if neither exists, the CDS
`ID` is used. Multi-value `Parent` attributes are preserved by emitting a
record for each parent. Duplicate FASTA identifiers in the genome input are
rejected rather than silently overwritten.

## Consumers and limitations

The existing GMAP and primer rules consume the selected domain CDS sequence.
The existing FlashFry rule also continues to consume this CDS-derived FASTA for
compatibility; because it is spliced and omits introns, it is **not by itself a
genomic-locus-valid CRISPR target reference**. That limitation must remain clear
until a separate genomic-locus/guide-validation change is implemented.

Existing files named `mrna.fasta` are not migrated automatically. Re-run the
dataset loader to create `cds_sequences.fasta`, and re-run affected main-workflow
rules after updating. CDS-derived sequences do not contain UTRs or other
non-coding transcript sequence.
