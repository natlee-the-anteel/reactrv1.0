# User configuration validation

The recommended `workflow/Snakefile` entry point reads `config/config.yaml`.
The historical root `Snakefile` and `scripts/LoadDatasets.smk` entry point
read root `config.yaml`; the two production examples are kept synchronized.
The startup validator in `bin/config_validation.py` runs before workflow
rules are included, so malformed user inputs fail before expensive work.

## Required user inputs

- `assembly_accessions`: provide both `target` and `base` accessions for
  reproducible runs. Explicit accessions are required unless exploratory
  taxon discovery is enabled. `taxon_ids` can also be supplied and is used
  when NCBI discovery is intentionally enabled.
- `queries`: a non-empty mapping of query names to FASTA text. Names may use
  letters, digits, periods, underscores, and hyphens. Each query must contain
  at least one FASTA header (a line beginning with `>`).

## Parameterized MCScanX thresholds

The `mcscanx` section is required and retains the defaults verified against
the pinned upstream MCScanX v1.0.0 executable:

| Key | Flag | Meaning / units | Default |
| --- | --- | --- | ---: |
| `s` | `-s` | Minimum genes in a collinear block (genes) | 5 |
| `g` | `-g` | Gap penalty (non-positive integer score) | -1 |
| `m` | `-m` | Maximum gaps in a block (gaps) | 25 |
| `e` | `-e` | Alignment significance E-value (dimensionless) | 1e-5 |

These values preserve the existing executable defaults. Validation rejects
missing keys, booleans masquerading as integers, invalid signs, and non-finite
or non-positive E-values. See [MCScanX parameter provenance](mcscanx_parameters.md)
for the pinned source and the upstream README discrepancy concerning `-m`.

## Scientific thresholds

The `thresholds` mapping exposes the previously hardcoded settings below.
Defaults retain the prior workflow values; E-values are dimensionless,
identity/duplicate identity are fractions or percentages as named, sequence
lengths and motif widths are residues, bootstrap values are replicate counts,
primer sizes are nucleotides, and primer Tm is °C.

| Section / key | Meaning | Default |
| --- | --- | ---: |
| `blast.target_evalue` | Target BLASTP E-value cutoff | 1e-10 |
| `blast.target_min_identity` | Target hit minimum identity (%) | 15 |
| `blast.target_max_hits_per_query` | Retained hits per query | 5 |
| `blast.target_max_target_seqs` | BLAST search target-sequence cap | 1000 |
| `blast.base_evalue` | Base BLASTP E-value cutoff | 1e-5 |
| `blast.base_max_target_seqs` | Base BLAST search target-sequence cap | 5 |
| `hmmer.min_protein_length` | Minimum protein length passed to HMMER | 20 aa |
| `hmmer.sequence_evalue` / `domain_evalue` | HMMER sequence/domain reporting cutoffs | 10 / 10 |
| `hmmer.query_cpus` / `combined_cpus` | HMMER CPU counts | 4 / 8 |
| `iqtree.duplicate_identity` | Pairwise identity at/above which sequences collapse | 0.995 |
| `iqtree.ultrafast_bootstrap_replicates` | UFBoot replicates | 1000 |
| `iqtree.threads` | IQ-TREE threads | 4 |
| `meme.motifs` / `min_width` / `max_width` | Motif count and motif-width bounds | 10 / 6 / 50 aa |
| `primers.*_product_size` | qPCR / validation / cloning product-size ranges | 80-150 / 300-800 / 700-1500 bp |
| `primers.min_size` / `optimal_size` / `max_size` | Primer length bounds/target | 18 / 20 / 25 nt |
| `primers.min_tm` / `optimal_tm` / `max_tm` | Primer melting-temperature bounds/target | 57 / 60 / 63 °C |
| `primers.search_max_mismatches` | EMBOSS primersearch mismatch allowance | 0 |

Validation rejects missing sections/keys, booleans used as numbers, non-finite
values, invalid ranges, and inconsistent primer size/Tm or MEME width bounds.
The HMMER reporting cutoffs explicitly equal HMMER's standard default
reporting thresholds; users may override them deliberately. Tool-specific
parameters not represented here (including DIAMOND, other MEME options, and
method-specific settings in optional modules) remain unchanged and should be
added only after version-specific verification. Internal output templates
remain in the existing config layout pending the coordinated schema migration.
