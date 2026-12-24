# Software and database version inventory for the full-study run

**Run basis:** full-study workflow run [#51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309), source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`. This inventory separates versions recorded for that completed run from pins in the repository's current environment files. Do not use benchmark-runner versions as substitutes for full-study versions.

| Component | Recorded or pinned version | Evidence location | Citation | Audit note |
| --- | --- | --- | --- | --- |
| Snakemake | 8.25.5 | archived controller environment | Köster & Rahmann (2012); Mölder et al. (2025) | workflow engine |
| Python | 3.12.10 | archived controller environment | — | runtime |
| Biopython | 1.85 | archived controller environment | Cock et al. (2009) | Python bioinformatics library |
| BLAST+ | 2.16.0 | archived controller environment | Camacho et al. (2009) | sequence similarity search |
| DIAMOND | 2.1.12.166 | execution banner / sequence environment | Buchfink et al. (2021) | protein alignment |
| HMMER | 3.4 | archived controller environment | Eddy (2011) | profile HMM search |
| Pfam | 39.0 | setup script pinned release | Mistry et al. (2021) | database release, distinct from HMMER software |
| MUSCLE | 5.3 | archived controller environment | Edgar (2022) | multiple sequence alignment |
| IQ-TREE | 3.0.1 | archived controller environment | Wong et al. (2026) | phylogenetic inference |
| MCScanX | commit `80282092163088f1315e5bc9d45707771f30287d`; REACTR patch `dag-score-vector-bounds-v1` | build marker and run log | Wang et al. (2012) | patched build of pinned upstream source; cite the local patch in methods |
| KaKs_Calculator | 2.0.1 | `workflow/envs/phylogeny.yaml` package pin | Wang et al. (2010) | workflow dependency version; confirm archived environment export before describing as executable-observed |
| EMBOSS | 6.6.0 | controller environment pin | Rice et al. (2000) | utility suite |
| SAMtools | 1.22 | `workflow/envs/sequence.yaml` package pin | Li et al. (2009) | workflow dependency version; confirm archived environment export before describing as executable-observed |
| FlashFry | 1.15 | immutable release URL in setup script | McKenna & Shendure (2018) | CRISPR target design component |
| NCBI Datasets CLI | 18.44.1 | `study/manifests/datasets.yaml` recorded version | O'Leary et al. (2024) | use this historical run version, not current controller pin 18.30.1 |
| MEME Suite | exact executable version not recorded | motif rules invoke MEME; version absent from captured full-study env manifest | Bailey et al. (2009) | do not report an exact version until recovered |

## License and release checks

This inventory records the scientific/software citation and version evidence; it is not a completed license audit. Verify the license and redistribution obligations for each executable, database and external asset against the exact release and license files before software release. In particular, keep the Pfam database attribution/license distinct from the HMMER software citation, and review FlashFry, MCScanX, KaKs_Calculator, EMBOSS, NCBI Datasets and OrthoDB release terms. Preserve the full license/NOTICE bundle in the immutable software release.

## Version discrepancy

The full-study input manifest records NCBI Datasets CLI 18.44.1. The current `workflow/envs/controller.yaml` has since been updated to pin 18.30.1. The manuscript names 18.44.1 as the run-specific retrieval version and does not imply the current environment pin produced the historical run. The separate benchmark runner environment is also not a substitute for the full-study environment.
