# Software and environment inventory

This inventory distinguishes versions observed in the historical study environment from versions declared in repository environment files and from assets built or downloaded by the installer. A declared pin is not evidence that an executable of that version ran in a historical workflow.

## Historical study run

| Component | Version / identifier | Evidence class | Interpretation |
| --- | --- | --- | --- |
| Python | 3.12.10 | Observed controller runtime | Recorded in the full-study run manifest and version output. |
| Snakemake | 8.25.5 | Observed controller runtime | Recorded in the full-study run manifest and version output. |
| NCBI Datasets CLI | 18.30.1 | Observed full-study workflow runtime and download executable | The full-study run manifest records this controller version; the download rule invokes this executable in the fresh work directory. |
| HMMER | 3.4 | Observed executable banner | Captured in full-study workflow output. |
| DIAMOND | 2.1.12.166 | Observed executable banner | Captured in full-study workflow output. |
| MEME Suite | 5.5.9 | Declared rule-environment pin only | Present in workflow/envs/annotation.yaml. The historical full-study archive does not record a runtime meme -version banner or a separate rule-environment lock proving the resolved executable. |
| BLAST+ | 2.16.0 | Declared environment pin | Present in controller environment configuration; do not claim every BLAST executable's historical patch version without an observed version record. |
| Biopython | 1.85 | Declared environment pin | Present in controller environment configuration. |
| MUSCLE | 5.3 | Declared environment pin | Present in controller environment configuration. |
| IQ-TREE | 3.0.1 | Declared environment pin | Present in controller environment configuration. |
| EMBOSS | 6.6.0 | Declared environment pin | Present in annotation environment configuration. |
| SAMtools | 1.22 | Declared environment pin | Present in sequence environment configuration. |
| KaKs_Calculator | 2.0.1 | Declared environment pin | Present in phylogeny environment configuration. |
| Pfam | 39.0 | Pinned database release | Installer retrieves Pfam 39.0 and validates the compressed archive using the release checksum manifest. |
| FlashFry | 1.15 | Pinned external release | Installer uses the versioned release URL. |
| MCScanX upstream | Commit 80282092163088f1315e5bc9d45707771f30287d | Pinned source revision | The original full study used the unpatched upstream build. |
| REACTR MCScanX patch | dag-score-vector-bounds-v1 | Added after the full study | The later controlled benchmark used the pinned upstream source with this REACTR patch. |

## NCBI Datasets CLI: distinguish execution stages

The 2026-12-21 frozen dataset-package acquisition used a standalone Datasets CLI 18.44.1 executable and produced the checked-in archive/extracted-file checksums. The 2026-12-23 full-study workflow ran in a fresh work directory using the controller-installed CLI 18.30.1; the run manifest records 18.30.1. The later archive-inspection reference retrieval again used 18.44.1 and verified extracted reference files against the freeze manifest. Direct SHA-256 comparisons of files exposed in the full-run archive-inspection package found exact matches to the separate freeze manifest for the Arabidopsis genome FASTA, rice genome FASTA, and rice protein FASTA. The full archive inventory lists per-species download-provenance JSON, but those JSON contents and all remaining original package assets were not exposed in the inspection subset. Thus, three inputs are confirmed byte-identical; equivalence of every package component is still unverified. Do not conflate the two acquisitions.

## What the historical environment archive contains

The full-study Actions workflow recorded:

- A controller Conda environment YAML export created with conda env export --name reactr --no-builds.
- An explicit controller package list created with conda list --name reactr --explicit.
- Python, Snakemake, and Datasets CLI version output files.
- A Python pip-freeze output recorded by the study runner at execution start.
- Run logs, runner information, work directory, input/output inventory, and checksums.

The original workflow captured its controller Conda YAML and explicit package list before installing the pinned pytest and ruff validation packages. The execution runner separately recorded pip freeze after those dependencies were installed. The historical archive therefore contains the principal controller package inventory across two records, but not one final post-install Conda export. The controller records also do not lock the many separate Snakemake rule environments. The rule environments were created by Snakemake under its environment cache but were not individually exported in the historical archive. Software versions that are only pinned in workflow/envs/*.yaml must therefore remain classified as configured dependencies rather than observed runtime versions.

## Prospective environment capture

The full-study archival workflow is being updated to export the final controller environment after validation packages are installed, include both Conda and pip package inventories, export each resolved Snakemake rule environment in both readable and explicit package-list form, preserve its resolved package list, and capture the MEME executable version from the environment containing it. These are prospective safeguards. They do not reconstruct missing historical evidence for the already completed full-study run. For a new run, inspect the resulting per-rule environment directory inside the durable archive and confirm that all expected rule environments and executable-version records are present before claiming complete environment provenance.

## Benchmark build distinction

The controlled benchmark used repository commit c270ec0dc9923c104bb9ebb516c0866c1867ffc3. It includes the REACTR MCScanX bounds-safety patch dag-score-vector-bounds-v1 applied to upstream MCScanX commit 80282092163088f1315e5bc9d45707771f30287d. The full study was executed from the earlier source commit 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a before this patch. Treat these as two related but distinct software states.

## Release checks still required

The inventory does not constitute a complete software bill of materials or a license audit. Before release, record the exact final OCI/Apptainer image digest(s), archive per-rule Conda lockfiles, verify the resolved MEME version, and review license and attribution terms for every enabled executable, database, and redistributed external asset. Also verify that the source revision and files associated with the Zenodo DOI match the intended release.
