# Independent sequence and annotation mapping checks

`bin/sequence_reference.py` compares predicted transcript/CDS/protein FASTA records with pinned independent references and checks protein → transcript → gene relationships in GFF3. It writes a JSON summary and a sibling `.exceptions.tsv` table. Biopython (already included in `dev/requirements-dev.txt`) supplies the standard genetic-code translation.

## Example

```bash
python bin/sequence_reference.py \
  --predicted-transcripts results/transcripts.fasta \
  --reference-transcripts tests/fixtures/sequence_reference/public_at1g01010_transcript.fasta \
  --reference-transcripts-sha256 07108f12a379228aeb00205e6990fce159b2540ca26426ce4997ef161c49cff6 \
  --predicted-cds results/cds.fasta \
  --reference-cds tests/fixtures/sequence_reference/public_at1g01010_cds.fasta \
  --reference-cds-sha256 a32438dfd2656213605273574dd1cdac6970d4c3601b8a6a477a68e38c865676 \
  --predicted-proteins results/proteins.fasta \
  --reference-proteins tests/fixtures/sequence_reference/public_at1g01010_protein.fasta \
  --reference-proteins-sha256 42cb651330f30c794b4f1c5d67c9a4f7c9d2605378cc2afcd72f4ae8b0d91c31 \
  --partial-model-ids AT1G01010.1 \
  --output validation-results/sequence-reference.json
```

The bundled Arabidopsis fixture is deliberately only a 60-nt transcript excerpt, 60-nt CDS excerpt, and corresponding 20-aa protein excerpt. It is a public positive-control input, not a complete gene model and not an accuracy benchmark. The partial-model flag prevents the validator from claiming terminal completeness can be assessed for that excerpt. See `tests/fixtures/sequence_reference/README.md` and `manifest.json` for provenance and checksums.

## Comparison and QC semantics

- FASTA IDs match exactly unless an explicit TSV `--aliases` (`alias`, `canonical_id`) is supplied. No implicit version stripping or fuzzy matching occurs.
- DNA sequence comparison normalizes case and U → T; protein comparison normalizes case only.
- Each ID is categorized as exact match, length mismatch, sequence mismatch, missing prediction, or missing reference. Exact-match rates use the union of normalized IDs as the denominator.
- Translation QC reports CDS frame remainder, internal stops, terminal-stop presence, and reference-protein agreement. Terminal completeness is assessable only for models not listed by `--partial-model-ids`.
- Optional GFF3 checks require `--gff3`, `--expected-mappings`, and `--expected-mappings-sha256` together. The expected TSV columns are `protein_id`, `transcript_id`, and `gene_id`. Unmapped, multiply mapped, and conflicting rows (including transcript parents without gene features) are retained as exceptions. A public AT1G01010.1 cross-reference table is included in the fixture directory; GFF3 checks still require a matching GFF3 and exact ID contract.
- Optional `--id-map` reads the reversible species identifier map and verifies that serialized transformed IDs restore to their original species/type/ID tuple.

A checksum mismatch stops the run. Exit status is 0 when comparisons and mappings have no exceptions, 1 when exception rows exist, and 2 for invalid input or failed checksum verification.

## Validation coverage and limitations

Synthetic unit tests remain distinct from public reference checks. Existing CDS reconstruction tests cover positive/negative strands, multi-exon ordering, split-codon phase, invalid phase, missing seqids, and known phase exceptions. New tests cover exact and mismatching sequence controls, translation/frame/internal-stop checks, mapping exceptions, and reversible IDs.

The public excerpt validates the comparator's ability to consume an independently published transcript/CDS/protein example. It does not include genomic sequence or a matched GFF3, so it does not independently prove exon reconstruction, strand handling, phase behavior, or annotation correctness on a public genome. Use a version-matched assembly/GFF3 and full reference sequences for those claims. Exact sequence agreement is evidence of concordance with a selected reference, not proof of biological validity; reference releases and gene models can differ.
