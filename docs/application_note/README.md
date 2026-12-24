# REACTR application-note package

This directory contains a journal-neutral application-note draft and an evidence audit. It is deliberately **not submission-ready**. The pinned two-species study has now completed on real Arabidopsis/rice inputs, and the OrthoDB v11 pilot concordance analysis is available. The corrected run-20 target-side gene-model QC diagnostics and checksummed summary are committed on `main` (PR #113 merged); the full per-record report is preserved in the durable OrthoDB evaluation archive. The two-species CDS/NCBI consistency comparison is complete and archived; the controlled 1/5/20-family benchmark matrix is complete (9/9 successful replicates) and archived; results are descriptive because hosted-runner CPU models varied and external-asset cache state differed. The manuscript now has primary citations for the major recorded software/database components. Independent audit, final container digest, MEME executable-version recovery/qualification, per-tool license review, DOI verification and venue selection remain outstanding.

## Contents

- [Manuscript draft](manuscript.md) — methods and results supported by run #20, OrthoDB v11 pilot, CDS/NCBI consistency analysis and target-side heuristic gene-model QC; performance evidence is now included with explicit runner/cache comparability limits.
- [Evidence status](evidence_status.md) — what can and cannot be claimed from verified outputs.
- [Claim/evidence matrix](claim_evidence_matrix.csv) — traceability requirements for every publication-facing claim.
- [Software/version inventory](software_inventory.md) — run-specific version evidence, primary citations, and remaining MEME/license checks.
- [Release checklist](release_checklist.md) — completed evidence and remaining gates.
- [Journal fit assessment](journal_fit.md) — checked Application Note requirements and remaining submission constraints.
- [Compact case-study evidence](../../study/results/publication_evidence/run20/README.md) — accession/checksum table, per-group OrthoDB metrics, CDS comparison, exception counts, and reproducible figure.

## Build an evidence snapshot

From the repository root, download and extract the [benchmark release archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1) into a directory named `benchmark-release`. The extracted archive includes the workflow-generated raw replicate JSONL at `benchmark-release/benchmark-summary/benchmark-raw.jsonl`.

~~~bash
python scripts/build_application_note.py \
  --validation validation-results/<run>/validation_report.json \
  --benchmark-jsonl benchmark-release/benchmark-summary/benchmark-raw.jsonl \
  --reference-comparison reference-comparison.json \
  --sequence-validation sequence-reference.json \
  --output-dir application-note-build
~~~

Inputs are optional. Missing inputs are recorded as **NOT PROVIDED**, never converted into zeroes or passes. The builder emits a machine-readable evidence inventory, a Markdown summary, and a CSV table. It does not run analyses or manufacture scientific results.

## Required before submission

1. Preserve the merged run-20 QC summary and full report from the [durable OrthoDB evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884); interpret QC counts as heuristic diagnostics only.
2. Retain the completed two-species CDS reconstruction/NCBI comparison from the [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590), including exact crosswalks, per-record outputs and all exceptions.
3. Review the completed controlled benchmark evidence at `study/results/benchmarks/run-51492873066/` and the [durable release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). All nine 1/5/20-family replicates passed; host CPU-model and asset-cache differences are documented and must be retained in interpretation.
4. Archive exact source commit, immutable container digest, full run and evaluation evidence, benchmark manifests/raw data, reference checksums, and generated figures/tables together.
5. Resolve the Zenodo concept/version DOI discrepancy and verify the repository's archived source.
6. Obtain an independent audit from a reviewer who did not implement the study or evaluation scripts.
7. Select a target journal and apply its current author instructions immediately before submission.

See [evidence status](evidence_status.md) for the current evidence gates and [the repository validation/benchmark guides](../automated_validation.md and ../benchmarks.md) for protocols.


The benchmark package includes the generated medians/ranges and SVG plots. These measurements do not remove the remaining independent-audit, container-digest, DOI-verification, and venue-selection gates.


The software citations are version-conscious: the full-study run's archived NCBI Datasets manifest records CLI 18.44.1; the repository's current controller environment has since pinned 18.30.1 for later executions. The exact MEME Suite executable version was not retained in the archived full-study environment record and is not guessed in the manuscript.
