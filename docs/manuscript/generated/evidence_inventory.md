# Generated REACTR evidence inventory

Generated with `scripts/build_manuscript_evidence.py` from the source inputs in this folder. The inventory distinguishes software validation, individual benchmark replicates, OrthoDB pilot concordance, and same-assembly CDS consistency. A PASS is limited to the named procedure; it does not mean biological ground truth or independent validation.

| Evidence | Status | Source | Source commit |
|---|---|---|---|
| software_validation | PASS | `docs/manuscript/generated/validation-summary.json` | `2eb28a3cc677c24bbe53ba35a2345305b9a63737` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:1` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:2` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:3` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:4` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:5` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:6` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:7` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:8` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| performance | PASS | `docs/manuscript/generated/benchmark-records.normalized.jsonl:9` | `c270ec0dc9923c104bb9ebb516c0866c1867ffc3` |
| reference_comparison | PASS | `docs/manuscript/generated/reference-comparison-input.json` | `6089edabb4f1b03517dfdabeebc39dea93f63098` |
| sequence_validation | PASS | `docs/manuscript/generated/sequence-validation-input.json` | `6089edabb4f1b03517dfdabeebc39dea93f63098` |

## Interpretation and limitations

- **Software validation:** 10/10 quick-profile checks passed on merge commit `2eb28a3cc677c24bbe53ba35a2345305b9a63737` ([run #51663515460](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51663515460), artifact #17799078668). The downloaded artifact ZIP SHA-256 is `0d9295c9c464167727547c58677cb66cf9191b179443ce220dcd4a9a109973b9`; the embedded `validation_report.json` SHA-256 is `574099145a11c25f729b8b8dc483da08bfe9a6bc6c43b51195b66d6a0ac1fce5`. All 10 required checks passed with 0 failed, warning, or skipped checks. This is offline software/configuration/fixture evidence; it did not test biological validity, independent reference agreement, or large-scale performance.
- **Benchmark:** all nine predeclared replicates (1, 5, and 20 families; three each) exited 0 and completed every scheduled Snakemake step. Timing is descriptive on heterogeneous hosted runners. The small jobs missed the external-assets cache, while medium/large jobs hit it; the timing interval excludes setup and staging.
- **OrthoDB:** 20 deterministic lexicographic pilot groups were evaluated from 26 qualifying candidates inspected; 8,533 of 8,559 search candidates were unexamined. TP=37, FP=32, FN=4; micro-F1=0.673, macro-F1=0.698. This is pilot concordance, not orthology ground truth.
- **CDS sequence comparison:** 90,835 of 90,836 uniquely mapped predictions were exact nucleotide matches; nine reference CDS records were unmatched. This is same-assembly reconstruction consistency, not independent experimental validation. Diagnostic exception categories can overlap.

## Rebuild

From the repository root, run:

```bash
python scripts/build_manuscript_evidence.py \
  --validation docs/manuscript/generated/validation-summary.json \
  --benchmark-jsonl docs/manuscript/generated/benchmark-records.normalized.jsonl \
  --reference-comparison docs/manuscript/generated/reference-comparison-input.json \
  --sequence-validation docs/manuscript/generated/sequence-validation-input.json \
  --output-dir docs/manuscript/generated
```

The source manifest maps each benchmark line to the original GitHub Actions artifact ID, ZIP checksum and record checksum, and maps the validation and scientific comparison inputs to their original run/artifact or committed summary file.
