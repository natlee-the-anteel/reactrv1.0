# Benchmark methodology

## Status
No new benchmark measurements are included in this change. Resource defaults,
anecdotal runtime descriptions, and CI durations are not benchmark results.
The checked-in CSV is an empty template until measured runs are performed.

## Experimental design
Benchmark the same tagged workflow revision and pinned software/database
versions across representative target/base genome sizes and query-family
sizes. Stratify genome inputs by recorded FASTA bytes and query families by
sequence count and total amino-acid length. Record accessions, checksums,
configuration, hardware, operating system, filesystem, scheduler, and tool
versions for every replicate.

Use at least three independent replicates per matrix cell where practical.
Use clean isolated output directories. Label warm/cold cache conditions and
keep concurrency, threads, and resource limits fixed within comparisons.

## Measurements
Record wall-clock duration, summed CPU time/CPU-hours, peak resident memory,
peak/final disk usage, Snakemake job count, and exit status. Record scientific
validation separately: gene-model QC, sequence/identifier integrity, and any
curated sensitivity/specificity metric with its reference truth set and
denominator. Missing outputs are not zero measurements.

## Reproduction
1. Record `git rev-parse HEAD`, `conda list --explicit`, database releases,
   and input SHA-256 checksums.
2. Validate configuration and capture `snakemake --dry-run`.
3. Run in a clean output tree on a documented host/scheduler.
4. Capture wall time, CPU, peak RSS, disk usage before cleanup, and job count
   from host/scheduler accounting and Snakemake logs.
5. Validate outputs with versioned reference checks; preserve raw logs and
   machine-readable results.

Populate [benchmark-results.csv](../benchmarks/benchmark-results.csv) only
with measured values. Include failed runs and explain exclusions.
