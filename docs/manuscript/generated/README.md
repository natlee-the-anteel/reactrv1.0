# Generated manuscript evidence inputs

This directory holds the normalized inputs and summary outputs used to prepare the REACTR manuscript evidence inventory.

## Contents
- `benchmark-records.normalized.jsonl`: one normalized row for each of the nine original benchmark records. Each row links to the original Actions artifact ID, download URL, artifact ZIP SHA-256 and embedded `benchmark-record.json` SHA-256.
- `validation-summary.json`: the 10/10 quick-validation result plus its original run, artifact and report checksums.
- `reference-comparison-input.json`: the claim-safe OrthoDB pilot concordance metrics; includes the path and Git blob SHA of the committed source summary.
- `sequence-validation-input.json`: the claim-safe same-assembly CDS comparison metrics; includes the path and Git blob SHA of the committed source summary.
- `source-manifest.json`: provenance map for every source input, the generator version, exact commits, workflow URLs and interpretation guardrails.
- `evidence_inventory.csv` and `evidence_inventory.md`: compact generated/curated inventory derived from those source records.

## Rebuild the inventory

From the repository root:

```bash
python scripts/build_manuscript_evidence.py \
  --validation docs/manuscript/generated/validation-summary.json \
  --benchmark-jsonl docs/manuscript/generated/benchmark-records.normalized.jsonl \
  --reference-comparison docs/manuscript/generated/reference-comparison-input.json \
  --sequence-validation docs/manuscript/generated/sequence-validation-input.json \
  --output-dir docs/manuscript/generated
```

The builder writes a row per replicate and separate rows for each evidence class. A `PASS` means the associated recorded test/evaluation/replicate completed under its stated procedure; it is not a claim of biological ground truth, independent validation or a general performance guarantee.

The benchmark records were extracted from run [#51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066). All nine source artifact ZIPs and all nine embedded record files were re-hashed locally and matched the checksums in the committed [benchmark evidence manifest](../../../study/results/benchmarks/run-51492873066/benchmark-evidence-manifest.json). The validation summary comes from [quick validation run #51663515460](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51663515460) on merge commit `2eb28a3cc677c24bbe53ba35a2345305b9a63737`; artifact #17799078668 was downloaded and checked. ZIP SHA-256: `0d9295c9c464167727547c58677cb66cf9191b179443ce220dcd4a9a109973b9`; embedded `validation_report.json` SHA-256: `574099145a11c25f729b8b8dc483da08bfe9a6bc6c43b51195b66d6a0ac1fce5`. The OrthoDB and sequence inputs cite their exact committed source-summary blob IDs in the JSON wrappers and source manifest.

**Interpretation:** the OrthoDB result is a deterministic lexicographic pilot subset (20 selected from 26 inspected; 8,533 candidates unexamined); the sequence result is same-assembly consistency, not independent experimental validation; benchmark measurements are descriptive on heterogeneous hosted runners.
