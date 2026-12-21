# REACTR application-note package

This directory contains a journal-neutral application-note draft and an evidence audit. It is deliberately **not submission-ready**: the repository currently has software-validation fixtures and a selected-but-not-frozen reference resource, but no completed independent biological benchmark export and no measured small/medium/large workflow benchmark records.

## Contents

- [Manuscript draft](manuscript.md) — methods and claim-safe narrative with explicit result placeholders.
- [Evidence status](evidence_status.md) — what can and cannot be claimed from the current repository.
- [Claim/evidence matrix](claim_evidence_matrix.csv) — traceability requirements for every publication-facing claim.

## Build an evidence snapshot

From the repository root, after collecting the relevant outputs:

```bash
python scripts/build_application_note.py \
  --validation validation-results/<run>/validation_report.json \
  --benchmark-jsonl benchmark-results/measurements.jsonl \
  --reference-comparison reference-comparison.json \
  --sequence-validation sequence-reference.json \
  --output-dir application-note-build
```

Inputs are optional. Missing inputs are recorded as **NOT PROVIDED**, never converted into zeroes or passes. The builder emits a machine-readable evidence inventory, a Markdown summary, and a CSV table. It does not run analyses or manufacture scientific results.

## Required before submission

1. Export and approve the exact OrthoDB v11 subset; record source URLs, license attribution, file sizes, SHA-256 values, and matching decisions in `benchmarks/reference/manifest.json`.
2. Run the reference comparator and sequence/mapping validator on complete, version-matched public inputs (not only the bundled excerpt).
3. Provision checksum-pinned small/medium/large workloads; obtain at least three replicates each in a documented environment.
4. Archive raw JSON/JSONL, logs, manifests, source commit, container recipe/image digest, and generated figures/tables together.
5. Resolve the Zenodo concept/version DOI discrepancy and verify the repository's archived source.
6. Select a target journal and apply its current author instructions immediately before submission.

See [evidence status](evidence_status.md) for the current blockers and [the repository validation/benchmark guides](../automated_validation.md and ../benchmarks.md) for protocols.
