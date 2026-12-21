# Resource requirements and execution profiles

REACTR declares Snakemake threads and scheduler-facing resources for expensive external-tool rules. Thread counts are passed to BLASTP, DIAMOND, HMMER, MUSCLE, IQ-TREE, and GMAP where the invoked command supports a worker option. MCScanX and `gmap_build` are treated as single-threaded because the workflow does not invoke a supported parallel mode for those commands. Other index-building rules request one thread unless configured otherwise.

## Resource configuration

The top-level `resources` mapping in the active configuration contains memory (`*_mem_mb`), disk (`*_disk_mb`), and runtime (`*_runtime_min`) requests for rule groups. These values are starting allocations, not measured resource requirements or predictions of total run size. Profile defaults and rule-level requests may be combined by Snakemake; inspect the planned DAG and effective resources before a large run.

FlashFry uses `flashfry_heap_mb` for Java `-Xmx`. Configuration validation requires this heap to be smaller than `resources.flashfry_mem_mb`, leaving room for JVM native memory and other process overhead.

Snakemake may cap a rule's effective thread count to the global core limit. Avoid launching multiple memory-intensive jobs concurrently on a small workstation. Reduce job concurrency when memory or disk is constrained.

## Local profile

The repository includes `profiles/local/config.yaml`. From the repository root:

```bash
snakemake -s workflow/Snakefile --profile profiles/local --use-conda --conda-frontend mamba
```

The profile sets a conservative local core/job limit. Tune it for the workstation rather than increasing concurrency blindly.

## Slurm profile

The `profiles/slurm/config.yaml` file is a site-neutral template using Snakemake's Slurm executor plugin. Install a compatible plugin in the controller environment before use:

```bash
conda install -c conda-forge -c bioconda snakemake-executor-plugin-slurm
snakemake -s workflow/Snakefile --profile profiles/slurm --use-conda --conda-frontend mamba
```

Set account, partition, QoS, scratch paths, and site-specific submission options in a local copy of the profile as required by your cluster. Validate with a small dry-run and one representative job before production submission; executor-plugin availability and cluster policy are site-specific.

## Manual overrides

Resource values can be overridden in configuration or through Snakemake command-line options. Example:

```bash
snakemake -s workflow/Snakefile --profile profiles/local --set-threads diamond_self_blastp=4 \
  --resources mem_mb=16000 disk_mb=50000
```

Use `--dry-run` first to inspect the DAG and requested resources. For reproducible capacity planning, record scheduler-reported peak memory, runtime, disk use, and CPU utilization. Do not treat example defaults as measured requirements.
