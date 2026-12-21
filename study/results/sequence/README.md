# CDS reconstruction versus NCBI references

This comparison evaluates reconstruction consistency for each frozen assembly:
Arabidopsis thaliana (GCF_000001735.4) and rice (GCF_001433935.1).

## Required inputs

For each species, provide:

- REACTR reconstructed CDS FASTA.
- NCBI frozen CDS, protein, RNA FASTA, and GFF3 from the exact assembly package.
- A manually reviewed, explicit tab-delimited alias map with columns
  `prediction_id`, `reference_cds_id`, `reference_protein_id`,
  `reference_rna_id`, and `reference_gene_id`. Use empty values only when
  the corresponding reference relationship cannot be established.

Identifiers are exact FASTA/GFF3 identifiers. The comparator does not infer
aliases from descriptions, gene symbols, substrings, or sequence similarity.
Duplicate and non-one-to-one mappings are retained as exceptions, not silently
resolved.

## Run

Run once per species, preserving the exact input files and checksums:

```bash
python study/scripts/compare_cds_to_ncbi.py --species arabidopsis \
  --predicted-cds PATH --reference-cds PATH --reference-proteins PATH \
  --reference-rna PATH --reference-gff3 PATH --aliases PATH

python study/scripts/compare_cds_to_ncbi.py --species rice \
  --predicted-cds PATH --reference-cds PATH --reference-proteins PATH \
  --reference-rna PATH --reference-gff3 PATH --aliases PATH
```

Outputs are written under `study/results/sequence/`:

- `<species>_records.tsv`: one row per alias row, with mapping, sequence,
  length, frame, translation, RNA, and transcript/gene relationship results.
- `<species>_exceptions.tsv`: explicit per-record exceptions, including
  unmapped records and duplicate/ambiguous identifiers.
- `<species>_summary.json`: counts, rates with denominators, and SHA-256
  checksums for every supplied input.
- `aggregate_summary.json`: created once both species summaries exist; sums
  count numerators and denominators before calculating aggregate rates.

A non-zero exit code indicates one or more exceptions; inspect the exception
table rather than discarding or repairing records.

## Interpretation and limitations

This is a reconstruction/consistency check against NCBI annotation for the
same assembly. It is not independent experimental validation, does not prove
biological correctness, and cannot establish annotation truth. NCBI records
are the comparison reference, not an independent biological ground truth.
Alias-map completeness and correctness remain a documented human-reviewed
input. Translation uses the standard nuclear genetic code; non-standard
translation tables, organellar CDS, partial CDS, and alternative genetic-code
exceptions require separate explicit treatment before interpreting their
translation checks.

No biological results are committed by this change. The actual frozen
assemblies, reconstructed CDS, and reviewed alias maps must be supplied to
produce study results.
