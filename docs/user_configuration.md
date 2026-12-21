# User configuration validation

REACTR still reads the existing `config.yaml`; this change adds a small
startup validation boundary without changing the Snakemake rule interfaces or
moving internal output-path templates. Validation runs before the workflow
rules are included, so malformed user inputs fail before expensive work.

## Required user inputs

- `taxon_ids` or `assembly_accessions`: both `target` and `base` species
  must be resolvable. Assembly accessions take precedence in the existing
  download workflow when both are supplied.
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

## Scope boundary

This is the first validated public-input boundary, not a completed audit of
every scientific threshold in BLAST, DIAMOND, HMMER, MEME, IQ-TREE, or primer
design. Those tools' existing parameters must be inventoried against the
actual pinned tool versions before exposing additional values; defaults must
not be guessed or scientifically changed. Internal output templates remain
in `config.yaml` pending the coordinated schema migration.
