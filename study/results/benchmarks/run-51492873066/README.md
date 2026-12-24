# Controlled Arabidopsis–rice benchmark results (run #51492873066)

- Workflow run: https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066
- Durable release: https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1
- Benchmark source commit: `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`
- Source full-study run: [#51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309), source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`
- Base/reference: *Arabidopsis thaliana*, GCF_000001735.4 (genome FASTA 121,164,952 bytes)
- Target: *Oryza sativa* subsp. *japonica*, GCF_001433935.1 (genome FASTA 379,109,349 bytes)
- Protocol: nested 1/5/20 OrthoDB v11 pilot families; three replicates per scale; four Snakemake cores; pre-staged genome, annotation and proteome inputs.
- Summary status: **complete** — 9 records received, 9 successful, 0 failed/incomplete.

## Summary

| Workload | Families | Query residues | Successful replicates | Median wall time, min (min–max) | Median CPU, h (min–max) | Median sampled peak RSS, GiB (min–max) | Median output directory, GB | Median whole work directory, GB | Snakemake steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 1 | 417 | 3/3 | 79.0 (67.6–79.1) | 3.51 (2.86–3.62) | 7.66 (7.42–8.56) | 0.147 | 7.560 | 571 |
| Medium | 5 | 1,486 | 3/3 | 112.7 (112.0–164.0) | 4.66 (4.65–6.42) | 8.33 (8.16–8.55) | 0.270 | 7.685 | 1,226 |
| Large | 20 | 9,179 | 3/3 | 192.4 (163.6–211.3) | 7.95 (7.09–9.02) | 8.59 (8.42–8.60) | 0.519 | 7.938 | 2,454 |

## Interpretation and limitations

These are descriptive resource measurements from the four-core GitHub-hosted Ubuntu runner class, not a hardware-controlled scaling experiment. The runner label, visible core count and approximate memory allocation were constant, but the recorded CPU models varied between replicates. Conda cache was hit in all nine jobs. External bioinformatics asset cache was missed in all three small replicates and hit in all six medium/large replicates; the small jobs started concurrently and raced to populate the cache. The asset installation/setup step completed before the timed Snakemake interval, so it is excluded from wall time, but the differing cache states remain visible in the raw records.

Peak aggregate RSS and process-tree CPU are sampled every 200 ms and may miss shorter-lived processes. Disk usage is measured recursively after completion. Output-directory size is reported separately from whole-work-directory size; the latter includes approximately 7.411 GB of staged reference inputs. The OrthoDB family selection is lexicographic and is not random or exhaustive. Do not infer linear scaling, general performance on other hardware, or biological validation from these observations.

## Reproduction

Use the durable release to retrieve the raw replicate records, logs, environment exports, generated workload configs/queries and stage manifest. The summary was produced by the repository implementation [`benchmarks/summarize_benchmarks.py`](../../../../benchmarks/summarize_benchmarks.py). After downloading and extracting the release archive, rerun it from the repository root:

```bash
python benchmarks/summarize_benchmarks.py \
  --records-dir /path/to/extracted/benchmark-raw \
  --output-dir /tmp/reactr-benchmark-summary
```

The `benchmark-evidence-manifest.json` maps each exact record to its GitHub Actions artifact ID, artifact ZIP SHA-256, record SHA-256, workload/config checksum, source commit and durable release.
