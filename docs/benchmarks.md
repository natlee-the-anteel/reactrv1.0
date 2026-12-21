# Benchmark methodology and runner

## Status and workload readiness

The measurement runner is implemented, but **no benchmark results are claimed**. The small, medium, and large workload slots in [workloads.json](../benchmarks/workloads.json) intentionally remain blocked. Issue #53 selected OrthoDB v11.0 and two plant assembly contexts, but did not export or checksum-pin an ortholog-group subset. Enabling workloads before those inputs are frozen would produce non-reproducible comparisons. See [reference dataset status](reference_benchmarks.md).

After approval, provision exact target/base FASTA, annotation, and query-family inputs for each scale. Record each file's SHA-256 in the manifest and set its status to `ready`. Document genome byte sizes, query counts, and total query residues; do not define scale solely by CPU count.

## Measurement protocol

Run at least three replicates per workload in fresh output directories. Cache state is an operator-supplied label, not an automatic cache flush. Use `cold` or `warm` only when the host cache protocol is controlled and documented. Keep configuration and concurrency fixed within comparisons.

The runner samples the complete process tree every 200 ms using psutil. It records sampled peak RSS, summed sampled CPU time in CPU-hours, wall time, output-directory disk bytes, and best-effort Snakemake job count parsed from logs. Very short-lived children may fall between samples; scheduler accounting is preferred for authoritative cluster-wide resource use. Disk bytes are measured after completion, not peak transient use.

Every input entry must provide a path and expected SHA-256. Missing files/hashes and mismatches fail closed. JSONL records include exact command, input hashes/sizes, config, commit, host/CPU/RAM/OS, Python and Snakemake versions, timestamps, and log paths. Preserve raw records and failed runs.

## Reproduction

Inspect the workload manifest:

```bash
python bin/benchmark_reactr.py --manifest benchmarks/workloads.json --dry-run
```

After pinning inputs and setting selected workloads to `"status": "ready"`:

```bash
python bin/benchmark_reactr.py --manifest benchmarks/workloads.json \
  --workload small --workload medium --workload large \
  --replicates 3 --cache-state unspecified --output benchmark-results
```

Results append to `measurements.jsonl` and `measurements.csv`; each run has separate logs and output. Existing run directories are never overwritten. A failed workload makes the command fail while retaining measurements.

Report replicate medians and variability, retaining failed/excluded runs. Do not make speedup claims from one run.

## Limitations

Process-tree RSS and CPU are sampled and may undercount short-lived processes. Snakemake job count is best-effort log parsing. For distributed execution, record scheduler accounting, filesystem type/mount, cache protocol, scheduler, and external tool/database versions. No optimization is proposed until measurements identify a bottleneck; verify output equivalence with stable hashes or domain-appropriate comparisons before/after optimization.
