# Controlled benchmark methodology and results

## Completed measurement

The controlled Arabidopsis–rice benchmark was completed in [workflow run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066). All nine predeclared replicates succeeded: three each for 1, 5 and 20 nested OrthoDB v11 query-family workloads. Each replicate used four Snakemake cores, the same pinned repository commit (`c270ec0dc9923c104bb9ebb516c0866c1867ffc3`), source study run #20 (`1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`), the exact same pre-staged genome/annotation/proteome inputs, and a fresh work directory.

| Workload | Families | Query residues | Replicates | Median wall time, min (min–max) | Median CPU hours (min–max) | Median sampled peak RSS, GiB (min–max) | Median output footprint, GB | Snakemake steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 1 | 417 | 3/3 | 79.0 (67.6–79.1) | 3.51 (2.86–3.62) | 7.66 (7.42–8.56) | 0.147 | 571 |
| Medium | 5 | 1,486 | 3/3 | 112.7 (112.0–164.0) | 4.66 (4.65–6.42) | 8.33 (8.16–8.55) | 0.270 | 1,226 |
| Large | 20 | 9,179 | 3/3 | 192.4 (163.6–211.3) | 7.95 (7.09–9.02) | 8.59 (8.42–8.60) | 0.519 | 2,454 |

All replicate status/step counts, raw measurements, summaries and six SVG plots are preserved in [`study/results/benchmarks/run-51492873066/`](../study/results/benchmarks/run-51492873066/README.md) and the [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). The `benchmark-evidence-manifest.json` provides the SHA-256 of each raw record and its containing GitHub Actions artifact ZIP, plus workload/config hashes.

## Frozen design and staging

| Role | Species | Taxid | NCBI assembly |
| --- | --- | ---: | --- |
| Base/reference | *Arabidopsis thaliana* | 3702 | GCF_000001735.4 |
| Target | *Oryza sativa* subsp. *japonica* | 39947 | GCF_001433935.1 |

The workload groups are nested and lexicographically selected from the frozen OrthoDB v11 pilot; they are not a random or exhaustive sample. Query residues were 417, 1,486 and 9,179 for the 1-, 5- and 20-family workloads. The base and target genome FASTA files staged from run #20 were 121,164,952 and 379,109,349 bytes, respectively. The shared staged-input manifest SHA-256 is `6f5759db11a9dea9714a2f8e119fd3798a2dd799be5c92ddcec2149e1c2dc088`.

The timer begins immediately before full Snakemake execution and stops when the process exits. Archive download, input staging, Conda and external-asset setup, query/config generation, dry-run, and report generation are excluded. Each run uses a fresh work directory; no intermediate Snakemake outputs are shared across replicates.

## Cache and host comparability

Conda cache was hit in all nine replicates. External bioinformatics asset cache was missed in all three small replicates and hit in all six medium/large replicates. The small matrix jobs began concurrently, logged a cache miss for the pinned key and raced to populate it. Required pinned assets were installed before the timer began, so the cache-state difference is outside the timed interval; it remains recorded and disclosed rather than treated as identical cache state.

All nine jobs used the `ubuntu-24.04` runner label, four logical CPUs and approximately 16 GiB RAM. The actual CPU models varied between replicate VMs (AMD EPYC 7763, EPYC 9V74, EPYC 9V45, Intel Xeon 6975P-C and Xeon Platinum 8573C). Therefore the results are descriptive measurements on this hosted-runner class; they are not a strict hardware-controlled scaling experiment. Do not infer linear scaling, a general cross-hardware runtime estimate, or performance for other workloads.

## Interpreting the 1- versus 20-family runtime

The 1-, 5- and 20-family workloads were nested query sets that reused the same staged Arabidopsis and rice reference assemblies, annotation and proteome inputs. The timed Snakemake DAG therefore contains shared reference-preparation work once per run, while family-specific search and downstream work grows with the number of queries. This design is consistent with why the median increased from 79.0 min (one family) to 192.4 min (20 families), rather than increasing twenty-fold. The benchmark did not isolate or separately time every shared versus query-specific rule, so this explanation is an interpretation of the nested DAG and workload design, not a measured causal decomposition. The input staging and external-asset installation were excluded from the timer.

## Measurement semantics and limitations

- Process-tree CPU time and peak aggregate RSS are sampled every 200 ms; short-lived processes may be missed.
- Disk footprints are recursive file-size scans after each run, not sampled peak-disk measurements.
- The output-directory footprint excludes the staged reference data; the whole work-directory footprint includes approximately 7.411 GB of staged reference files.
- The full workflow step counts were 571, 1,226 and 2,454 for the three workloads; all scheduled steps completed in all replicates.
- All three small runs have cache misses in the external-asset cache metadata; medium and large runs have cache hits. Environment/asset setup is excluded from wall time.
- The OrthoDB subset is a deterministic lexicographic pilot, not a random or exhaustive sample.

## Reproduction

Download the combined archive from the [benchmark Release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1), extract it, and run the checked-in summarizer from the repository root:

```bash
python benchmarks/summarize_benchmarks.py \
  --records-dir /path/to/extracted/benchmark-raw \
  --output-dir /tmp/reactr-benchmark-summary
```

The summarizer reads raw `benchmark-record.json` files recursively, preserves missing/failed replicates, and reports a workload median only if all three predeclared replicates succeeded and contain the metric. The release archive contains raw records, logs, environment exports, generated configs/query FASTAs, stage/workload manifests, summary JSON/TSV/CSV, and SVG plots. Earlier failed attempts #51479979644 and #51484720848 are diagnostic only and excluded from all reported results.
