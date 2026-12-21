# High-throughput batch manifests

REACTR batch mode separates three independently versioned manifest layers. The
files are YAML mappings with a `schema_version` (currently `1.0.0`) and a
non-empty list. See `tests/fixtures/batch/` for a compact three-species,
two-comparison, two-query example.

- **Species manifest**: one entry per reference assembly. Require a display
  `name`, NCBI `taxid`, and versioned `assembly_accession` (GCA or GCF).
  The stable species ID is derived from the assembly accession, not the display
  name or taxid. Prepared genome, proteome, annotation, and indexes live under
  `references/{species_id}/`; this is a reusable asset namespace.
- **Comparison manifest**: directed target/base species references plus a
  method and its complete parameter mapping. Its stable comparison ID hashes
  both species IDs, method, and parameters. Pair-level outputs live under
  `comparisons/{comparison_id}/` and can be consumed by any query family
  without recomputing the pair.
- **Query manifest**: named FASTA inputs and an explicit list of comparison
  names or IDs. Query IDs hash the name, path, and optional SHA-256. This layer
  represents gene-family/query characterization and links it to reusable
  comparison results.

IDs are hashes of canonical JSON (sorted keys, compact encoding). A change in
assembly accession, comparison direction, method, or comparison parameters
creates a new cache identity. Display names may change without invalidating
reference assets. Record software/database versions in the comparison
fingerprint supplied by the workflow integration; changing a tool/database
version must invalidate affected results.

## Validate and use the manifests

The validation API is `bin/batch_manifests.py`:

```python
from batch_manifests import load_batch_manifests

batch = load_batch_manifests(
    "config/batch/species.yaml",
    "config/batch/comparisons.yaml",
    "config/batch/queries.yaml",
)
```

Validation rejects duplicate assemblies, malformed/unversioned accessions,
unknown or ambiguous references, self-comparisons, malformed checksums, and
queries that reference unknown comparisons. It does not download assemblies
or fabricate analysis outputs.

## Storage layout and concurrency

Keep reusable reference assets and pair-level cache separate from mutable run
outputs. The helpers expose these paths:

```text
<storage-root>/
  references/<species_id>/       # prepared assembly and indexes
  comparisons/<comparison_id>/  # reusable pair-level results
  runs/<run_id>/                 # query-family and report outputs
```

A local filesystem, shared POSIX filesystem, institutional object store, or
cloud object storage can implement this layout; REACTR does not assume a
provider. For object storage, use immutable/versioned object keys and publish a
completion metadata object only after all outputs are uploaded. For POSIX/HPC,
write to a temporary path and atomically rename on the same filesystem.

Never let two jobs write the same run namespace. Use a unique, validated
`run_id` per submitted batch; retries of that batch reuse that namespace.
Reference and comparison cache writers should acquire an exclusive lock (for
example, atomic directory creation or an object-store conditional create),
write to a temporary location, verify checksums, then publish a completion
record. A cache is reusable only when the completion record says
`status: complete` and its fingerprint exactly matches the expected inputs.
Do not infer completion from the presence of an output file.

## Resumption and invalidation

Resume by revalidating all three manifests and comparing expected fingerprints
with completion records. Reuse a species cache when its versioned assembly
accession and preparation software/database fingerprint match. Reuse a
comparison cache when its ordered species IDs, method, parameters, and relevant
software/database versions match. Re-run only missing or stale cache entries;
then continue query characterization in the run namespace. A missing output,
checksum mismatch, absent completion marker, or changed fingerprint is a cache
miss. Never silently overwrite a valid cache: stage a replacement and publish
it under a new fingerprint.

The Python helper provides atomic JSON writes and checksum-gated cache
metadata publication. Workflow rules remain responsible for acquiring
cross-process locks and verifying checksums before trusting shared cache
entries. This keeps lock semantics explicit for local and distributed storage.

## HPC batch submission

Generate a manifest set once, validate it before submission, and submit one
Snakemake DAG per run ID. For Slurm, a site can wrap the normal Snakemake
submission in its own profile (resource limits, partition, account, and
executor settings are site-specific):

```bash
RUN_ID="batch-$(date -u +%Y%m%dT%H%M%SZ)"
snakemake --snakefile Snakefile --configfile config.yaml \
  --cores 1 --rerun-incomplete --printshellcmds
```

Use the same `RUN_ID` for a deliberate retry and a new ID for an independent
batch. Configure scheduler-specific resources in the site's Snakemake profile;
do not hard-code a cloud vendor, queue, or cluster account in the manifests.

## Current integration boundary

This change establishes and tests the manifest schema, stable identities,
cache metadata contract, and storage namespaces. The existing single
target/base Snakefile still uses its legacy `config.yaml` path templates;
adopting the manifest model in production rule DAGs requires migrating those
rules to consume species/comparison/query records and to acquire distributed
cache locks. Until that DAG migration is complete, use this layer to validate
batch definitions and design cache locations, not as a claim that the legacy
Snakefile already executes arbitrary multi-species batches.
