# REACTR user manual

This manual accompanies the REACTR Computer Note and provides a minimal route from a clean checkout to a first workflow run. The full user-facing references remain in [installation](../installation.md), [configuration](../../config/README.md), [configuration parameters](../user_configuration.md), [input/output specifications](../inputs_outputs.md), and [troubleshooting](../troubleshooting.md).

## Requirements

REACTR is a Snakemake workflow. The supported installation path uses Miniforge/Conda and Mamba. A normal analysis requires network access to retrieve NCBI datasets and required external assets, adequate disk space for genome/annotation files and derived databases, and compute resources appropriate to the configured analyses. The repository provides Docker and Apptainer build recipes. The published CI container currently targets Linux/amd64. The setup script supports Linux x86_64/aarch64 and macOS Intel/Apple Silicon; on Windows, use WSL2. The OCI image tested by CI is narrower (Linux/amd64).

## Install

```bash
git clone https://github.com/natlee-the-anteel/reactrv1.0.git
cd reactrv1.0
bash setup.sh
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate reactr
```

The installer bootstraps Miniforge when Conda is not available, creates the controller environment, prepares rule environments and installs pinned external assets. It does not modify shell startup files. If Miniforge is installed in another location, source that installation's Conda shell hook instead.

This clone command checks out the current default branch and is not an immutable version pin. For exact source recovery of the archived full study, check out commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`; the controlled benchmark was run from commit `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`. These are separate evidence revisions, not a semantic release tag. A final semantic release and matching Zenodo archive remain pending.

## Configure a study

Edit `config/config.yaml`. For a reproducible study, set explicit NCBI Assembly accessions for both species:

```yaml
taxon_ids:
  target: 39947
  base: 3702

assembly_accessions:
  target: GCF_001433935.1
  base: GCF_000001735.4

allow_taxon_discovery: false

queries:
  EXAMPLE_FAMILY: |
    >query_protein_1
    MPEPTIDESEQUENCE
```

Replace the example query sequence with the protein FASTA records for the gene family of interest. Each query is a named YAML entry containing one or more FASTA records. The species roles are generic: `base` is the reference/comparison species and `target` is the species in which candidate family members are sought. Do not leave the example selectors or sequences unchanged for an unrelated study.

Taxonomy-based assembly discovery is optional and disabled by default. Set `allow_taxon_discovery: true` only when intentionally exploring without an explicit assembly accession. Discovery fails when NCBI does not resolve exactly one assembly. Review `isoform_policy`, search thresholds, database versions, resources and optional phylogeny parameters for the biological question.

Validate the YAML and configuration schema before launching a large run:

```bash
python -c 'import yaml; from pathlib import Path; import sys; sys.path.insert(0, "bin"); from config_validation import validate_user_config; validate_user_config(yaml.safe_load(Path("config/config.yaml").read_text()))'
```

The legacy root `config.yaml` is retained for compatibility entry points. New runs should use `config/config.yaml` with `workflow/Snakefile`.

## Plan and run

Inspect the planned workflow first:

```bash
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 8 --dry-run
```

Then execute the workflow:

```bash
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 8
```

For a local profile, use:

```bash
snakemake -s workflow/Snakefile --profile profiles/local --use-conda --conda-frontend mamba
```

For a cluster, adapt the supplied Slurm profile to local account, partition, scratch and executor requirements. See [resource profiles](../resources.md).

## Platforms and resource planning

The documented setup targets Linux (x86_64 and aarch64) and macOS (Intel and Apple Silicon); Windows users should use WSL2. There is no single measured minimum RAM or disk requirement across all workflows and reference genomes. Rule-level resource requests are scheduler starting values, not whole-run requirements; see [resource profiles and resource semantics](../resources.md). In the controlled 1/5/20-family benchmark, median sampled peak aggregate RSS was 7.66, 8.33 and 8.59 GiB. The 20-family output footprint was 0.519 GB, while approximately 7.411 GB of staged reference data was present in the full work directory. Allow additional scratch space for downloaded assemblies, annotation databases, search indexes, temporary files and output growth.

## Inspect outputs

The main output groups are:

- `data/genome/{group}/`: genome, annotation, reconstructed CDS, indexes and assembly provenance.
- `data/proteome/{group}/`: prepared protein sequences and similarity-search databases.
- `data/mcscanx/`: gene identifiers, within-species duplication results and cross-species collinearity outputs.
- `output/{query}/`: query-scoped search, domain, alignment, phylogeny, annotation, visualization, promoter, primer and other enabled results.
- `reports/`: Markdown and JSON execution summaries when both assembly provenance manifests are available.

Inspect rule logs, status markers and provenance manifests before interpreting any absent optional output. Candidate search results should be inspected in their sequence and annotation context; they are not automatic functional annotations.

## Run the offline test fixture

From the repository root:

```bash
snakemake -s .test/fixture/Snakefile -c 1 -d .test/fixture --forceall
cat .test/fixture/results/summary.txt
```

The expected output is `2`, representing the two synthetic records in the fixture. The fixture's only rule counts non-header lines in `data/sequences.tsv`; it does not call BLASTP, HMMER, DIAMOND, MUSCLE, IQ-TREE, MCScanX or other REACTR biological modules. It is a small Snakemake execution smoke test, not a test of the biological analysis rules or a biological validation.

Run the full offline test suite with:

```bash
python -m pip install -r dev/requirements-dev.txt
python -m pytest -q
```

The tests use deterministic local fixtures and do not download full genomes or external databases. They cover selected parsers, configuration checks, provenance and workflow behavior; passing them does not prove biological accuracy for arbitrary species.

## Troubleshooting and reproducibility

Common issues include ambiguous assembly discovery, inconsistent annotation identifiers, missing external assets, unavailable optional dependencies and insufficient temporary storage. See [troubleshooting](../troubleshooting.md) and [run provenance](../run_provenance.md). Preserve the complete configuration, assembly accessions, input checksums, software inventory, workflow commit and logs when publishing an analysis.

The small offline fixture is intentionally not a substitute for the pinned Arabidopsis–rice full study. To reproduce that study, follow the pinned study configuration and manifests under `study/` and use the source/evidence archives listed in [supplementary materials](supplementary_materials.md).
