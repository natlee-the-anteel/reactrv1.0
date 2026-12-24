# Software, database and version inventory

**Historical full-study run:** [workflow #51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309), source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`. The full-study archive contains a `run_manifest.json`, execution logs and the recorded run directory. It does **not** contain a complete Conda package export for every rule environment. This inventory therefore distinguishes versions observed in the run from dependency/external-asset pins; do not present all rows as runtime-observed.

| Component | Version / identifier | Evidence location | Evidence class | Citation / notes |
| --- | --- | --- | --- | --- |
| Python | 3.12.10 | `run_manifest.json` | Observed runtime | Controller Python version. |
| Snakemake | 8.25.5 | `run_manifest.json` | Observed runtime | Köster & Rahmann (2012); Mölder et al. (2025). |
| NCBI Datasets CLI | 18.30.1 | `run_manifest.json` environment | Observed runtime for original full-study run | Conflicts with the version in the dataset specification and later validation downloader; see discrepancy below. |
| NCBI Datasets CLI | 18.44.1 | `study/manifests/datasets.yaml`; later archive-inspection `sequence/ncbi-reference-inputs/ncbi-reference-inputs.json` | Declared dataset-manifest version / observed later validation-download version | Do not attribute this version unambiguously to the original full-study run. O'Leary et al. (2024). |
| HMMER | 3.4 | Full-study stdout executable banner | Observed executable banner | Eddy (2011). |
| DIAMOND | 2.1.12.166 | Full-study stderr executable banner | Observed executable banner | Buchfink et al. (2021). |
| Biopython | 1.85 | `workflow/envs/controller.yaml` | Dependency pin | Cock et al. (2009); package resolution was not captured in the run manifest. |
| BLAST+ | 2.16.0 | `workflow/envs/controller.yaml` | Dependency pin | Camacho et al. (2009); do not infer an unlogged executable banner. |
| MUSCLE | 5.3 | `workflow/envs/controller.yaml` | Dependency pin | Edgar (2022). |
| IQ-TREE | 3.0.1 | `workflow/envs/controller.yaml` | Dependency pin | Wong et al. (2026). |
| EMBOSS | 6.6.0 | `workflow/envs/controller.yaml` | Dependency pin | Rice et al. (2000). |
| SAMtools | 1.22 | `workflow/envs/sequence.yaml` | Dependency pin | Li et al. (2009); confirm exact environment resolution before claiming runtime-observed. |
| KaKs_Calculator | 2.0.1 | `workflow/envs/phylogeny.yaml` | Dependency pin | Wang et al. (2010); confirm exact environment resolution before claiming runtime-observed. |
| Pfam | 39.0 | `scripts/setup.sh` pinned database release | Database release pin | Mistry et al. (2021); database release is distinct from HMMER. |
| FlashFry | 1.15 | Immutable release URL in setup script | External-tool release pin | McKenna & Shendure (2018); verify exact license/redistribution terms. |
| MCScanX | Upstream commit `80282092163088f1315e5bc9d45707771f30287d` | Setup script pin | Upstream source pin | Wang et al. (2012). The additional REACTR patch `dag-score-vector-bounds-v1` was added in PR #121 after full-study run #20; it applies to the later controlled benchmark run, not the historical run-20 execution. |
| MEME Suite | 5.5.9 declared in `workflow/envs/annotation.yaml`; exact historical run executable not captured | Environment pin is present, but the archived full-study run manifest does not capture an executable banner or full resolved package export | Declared pin; not independently observed runtime | Bailey et al. (2009); retain 5.5.9 as a declaration only, not a verified historical executable version. |

## NCBI Datasets CLI discrepancy

Three separate records must not be conflated:

1. The original full-study run manifest reports `datasets version: 18.30.1`.
2. The checked-in `study/manifests/datasets.yaml` declares `datasets version: 18.44.1`.
3. The later archive-inspection/reference-validation package manifest `sequence/ncbi-reference-inputs/ncbi-reference-inputs.json` records `datasets version: 18.44.1` for that separate validation download.

The archived full-run stdout also notes that 18.44.1 was available as a newer client, which is consistent with but does not override the 18.30.1 run-manifest observation. The assembly accessions and per-file checksums are versioned and were validated against the frozen manifest, but the CLI-version provenance for the original workflow run remains inconsistent. Resolve this discrepancy before claiming a single NCBI Datasets CLI version for the run.

## Benchmark-only MCScanX patch

The controlled benchmark run #51492873066 uses the post-study repository commit that includes PR #121's MCScanX vector-bounds patch. The patch retains the pinned upstream commit and changes only a stale C++ vector bound; the original run #20 used the pre-patch software state. Keep these histories separate in the manuscript.

## License and release checks

This is a citation/version inventory, not a completed license audit. Verify redistribution and attribution obligations for each executable, database and external asset against exact license files and release contents. In particular, keep Pfam database terms distinct from HMMER software terms and review FlashFry, MCScanX, KaKs_Calculator, EMBOSS, NCBI Datasets and OrthoDB. Preserve the full license/NOTICE bundle in the immutable software release.
