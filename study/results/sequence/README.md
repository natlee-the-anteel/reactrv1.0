# CDS reconstruction versus NCBI references

This comparison evaluates reconstruction consistency for each frozen assembly:
Arabidopsis thaliana (GCF_000001735.4; REACTR base) and rice
(Oryza sativa subsp. japonica, GCF_001433935.1; REACTR target).

## Inputs and provenance

The evaluation uses the exact accession-pinned NCBI CDS, protein, RNA, and
GFF3 files listed in `study/manifests/datasets.yaml`. The retrieval helper
downloads each accession package with NCBI Datasets CLI v2, checks the
assembly report's accession/taxid/name, and refuses any reference file whose
byte count or SHA-256 differs from the committed freeze manifest.

~~~bash
python study/scripts/fetch_frozen_ncbi_references.py \
  --manifest study/manifests/datasets.yaml \
  --datasets /path/to/datasets \
  --output-dir study/results/sequence/ncbi-reference-inputs
~~~

The compact `ncbi-reference-inputs.json` report records CLI version, package
provenance, assembly report, file sizes, and verified checksums. The large
reference files remain in the chosen output directory and are not committed.

## Reconstructing the study CDS

The original full-study run archived the target rice CDS FASTA, but its final
target list did not request the reusable base-species CDS FASTA. Reconstruct
both species from the exact genome and filtered GFF3 files in the run archive
using the same shared implementation as REACTR:

~~~bash
python study/scripts/reconstruct_study_cds.py --species arabidopsis \
  --genome PATH_TO_ARCHIVE/work/data/genome/base/genome.fna \
  --gff3 PATH_TO_ARCHIVE/work/data/genome/base/annotation.filtered.gff3 \
  --output-cds study/results/sequence/arabidopsis_reconstructed_cds.fasta \
  --report-dir study/results/sequence/reconstruction

python study/scripts/reconstruct_study_cds.py --species rice \
  --genome PATH_TO_ARCHIVE/work/data/genome/target/genome.fna \
  --gff3 PATH_TO_ARCHIVE/work/data/genome/target/annotation.filtered.gff3 \
  --output-cds study/results/sequence/rice_reconstructed_cds.fasta \
  --report-dir study/results/sequence/reconstruction \
  --archived-cds PATH_TO_ARCHIVE/work/data/genome/target/cds.fasta
~~~

The rice run must reproduce the archived target CDS record-for-record. A
mismatch is a hard failure; it must be investigated before comparisons are
reported. Reconstruction summaries preserve out-of-bounds and mixed-strand
exclusions separately and hash every input.

## Building exact NCBI crosswalks

Generate aliases from the exact NCBI identifiers and GFF3 feature graph; do
not write aliases by hand or infer them from gene symbols, descriptions,
substrings, version-stripping, or sequence similarity:

~~~bash
python study/scripts/build_ncbi_crosswalk.py --species arabidopsis \
  --predicted-cds study/results/sequence/arabidopsis_reconstructed_cds.fasta \
  --reference-cds study/results/sequence/ncbi-reference-inputs/arabidopsis/cds_from_genomic.fna \
  --reference-proteins study/results/sequence/ncbi-reference-inputs/arabidopsis/protein.faa \
  --reference-rna study/results/sequence/ncbi-reference-inputs/arabidopsis/rna.fna \
  --reference-gff3 study/results/sequence/ncbi-reference-inputs/arabidopsis/genomic.gff \
  --output-dir study/results/sequence

python study/scripts/build_ncbi_crosswalk.py --species rice \
  --predicted-cds study/results/sequence/rice_reconstructed_cds.fasta \
  --reference-cds study/results/sequence/ncbi-reference-inputs/rice/cds_from_genomic.fna \
  --reference-proteins study/results/sequence/ncbi-reference-inputs/rice/protein.faa \
  --reference-rna study/results/sequence/ncbi-reference-inputs/rice/rna.fna \
  --reference-gff3 study/results/sequence/ncbi-reference-inputs/rice/genomic.gff \
  --output-dir study/results/sequence
~~~

The crosswalk links prediction CDS IDs to exact NCBI CDS/protein accessions,
RNA FASTA record IDs, GFF3 transcript feature IDs, and gene IDs. RNA FASTA
identifiers and GFF3 transcript feature IDs are deliberately recorded in
separate columns because they need not be the same string. Missing, duplicate,
ambiguous, and one-to-many relationships remain explicit exceptions. A
prediction receives a unique CDS alias only when the exact accession-based
relationship is one-to-one.

## Comparing reconstructed CDS with NCBI

Run once per species:

~~~bash
python study/scripts/compare_cds_to_ncbi.py --species arabidopsis \
  --predicted-cds study/results/sequence/arabidopsis_reconstructed_cds.fasta \
  --reference-cds study/results/sequence/ncbi-reference-inputs/arabidopsis/cds_from_genomic.fna \
  --reference-proteins study/results/sequence/ncbi-reference-inputs/arabidopsis/protein.faa \
  --reference-rna study/results/sequence/ncbi-reference-inputs/arabidopsis/rna.fna \
  --reference-gff3 study/results/sequence/ncbi-reference-inputs/arabidopsis/genomic.gff \
  --aliases study/results/sequence/arabidopsis_aliases.tsv \
  --allow-exceptions

python study/scripts/compare_cds_to_ncbi.py --species rice \
  --predicted-cds study/results/sequence/rice_reconstructed_cds.fasta \
  --reference-cds study/results/sequence/ncbi-reference-inputs/rice/cds_from_genomic.fna \
  --reference-proteins study/results/sequence/ncbi-reference-inputs/rice/protein.faa \
  --reference-rna study/results/sequence/ncbi-reference-inputs/rice/rna.fna \
  --reference-gff3 study/results/sequence/ncbi-reference-inputs/rice/genomic.gff \
  --aliases study/results/sequence/rice_aliases.tsv \
  --allow-exceptions
~~~

`--allow-exceptions` still writes all records, summaries, and exception
tables; it changes only the exit status so known/unresolved biological records
do not prevent the second species report or artifact upload. The default
without that flag remains strict and returns non-zero when exceptions exist.

## Outputs

- `<species>_aliases.tsv`: exact one-to-one prediction-to-NCBI crosswalks,
  with distinct RNA FASTA and GFF3 transcript identifiers.
- `<species>_crosswalk_exceptions.tsv`: missing, duplicate, ambiguous, and
  unresolved identifier relationships.
- `<species>_crosswalk_summary.json`: mapping coverage, exception counts,
  and input/output SHA-256 values.
- `<species>_records.tsv`: one comparison row per alias row, with mapping,
  sequence, length, frame, translation, RNA, and transcript/gene relationship.
- `<species>_exceptions.tsv`: record-level unmapped, duplicate, sequence,
  translation, and annotation relationship exceptions.
- `<species>_summary.json`: counts, rates with denominators, interpretation,
  and SHA-256 checksums for every supplied input.
- `aggregate_summary.json`: created once both species summaries exist; sums
  count numerators and denominators before calculating aggregate rates.

All unresolved and ambiguous mappings remain visible; do not silently repair,
discard, or fuzzy-match records.

## Interpretation and limitations

This is a same-assembly reconstruction/consistency check against NCBI
annotation. It is not independent experimental validation, does not prove
biological correctness, and cannot establish annotation truth. NCBI is the
versioned comparison reference, not an independent biological ground truth.
Record completeness, assembly/annotation differences, isoform structure,
trans-splicing, organellar genetic codes, partial CDS, and NCBI's own
annotation quality constrain interpretation.

Translation currently uses the standard genetic code. Non-standard genetic
codes and organellar/exceptional translation cases must be explicitly
stratified before interpreting translation mismatches. Start-codon checks are
heuristic and must not be presented as proof of an invalid gene model.

No CDS-comparison biological metrics are asserted by the tooling alone. Report
actual metrics only after executing it against the archived reconstructed
sequences and the independently checksum-verified frozen NCBI reference files.
