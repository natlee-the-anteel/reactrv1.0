# REACTR application-note package

This directory contains a journal-neutral application-note draft and an evidence audit. It is deliberately **not submission-ready**. The pinned two-species study has now completed on real Arabidopsis/rice inputs, and the OrthoDB v11 pilot concordance analysis is available. The corrected run-20 target-side gene-model QC diagnostics and checksummed summary are committed on `main` (PR #113 merged); the full per-record report is preserved in the durable OrthoDB evaluation archive. The two-species CDS/NCBI consistency comparison is complete and archived; controlled performance replicates are now complete and archived. Independent audit, final container digest, DOI verification and venue selection are still outstanding.

## Contents

- [Manuscript draft](manuscript.md) — methods and results supported by run #20, OrthoDB v11 pilot, CDS/NCBI consistency analysis and target-side heuristic gene-model QC; controlled performance evidence is now included.
- [Evidence status](evidence_status.md) — what can and cannot be claimed from verified outputs.
- [Claim/evidence matrix](claim_evidence_matrix.csv) — traceability requirements for every publication-facing claim.

## Build an evidence snapshot

From the repository root, after collecting the relevant outputs:

~~~bash
python scripts/build_application_note.py \
  --validation validation-results/<run>/validation_report.json \
  --benchmark-jsonl benchmark-results/measurements.jsonl \
  --reference-comparison reference-comparison.json \
  --sequence-validation sequence-reference.json \
  --output-dir application-note-build
~~~

Inputs are optional. Missing inputs are recorded as **NOT PROVIDED**, never converted into zeroes or passes. The builder emits a machine-readable evidence inventory, a Markdown summary, and a CSV table. It does not run analyses or manufacture scientific results.

## Required before submission

1. Preserve the merged run-20 QC summary and full report from the [durable OrthoDB evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884); interpret QC counts as heuristic diagnostics only.
2. Retain the completed two-species CDS reconstruction/NCBI comparison from the [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590), including exact crosswalks, per-record outputs and all exceptions.
3. Review the completed [nine-replicate benchmark run](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066) and its [durable release archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1); replicate rows and manuscript summaries now report the observed measurements and runner limitations.
4. Archive exact source commit, immutable container digest, full run and evaluation evidence, benchmark manifests/raw data, reference checksums, and generated figures/tables together.
5. Resolve the Zenodo concept/version DOI discrepancy and verify the repository's archived source.
6. Obtain an independent audit from a reviewer who did not implement the study or evaluation scripts.
7. Select a target journal and apply its current author instructions immediately before submission.

See [evidence status](evidence_status.md) for the current evidence gates and [the repository validation/benchmark guides](../automated_validation.md and ../benchmarks.md) for protocols.
