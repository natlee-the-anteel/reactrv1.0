# Third-party software, databases and license/attribution review

This inventory is a preliminary release-readiness record, not legal advice and not a completed license audit. It lists directly declared tools, databases and important transitive/licensed assets observed in the current workflow configuration and setup. Before a semantic release, capture the exact Conda/pip package resolution, preserve the license texts shipped with those exact artifacts, review all transitive dependencies and generated/redistributed outputs, and publish an SPDX or equivalent SBOM plus a `THIRD_PARTY_NOTICES` bundle.

The repository's own code is licensed under the [MIT License](../LICENSE). That license does not override any upstream software, data or database terms.

## Direct tools and databases

| Component | Pinned/observed version | Current upstream license/terms | Distribution and release action |
| --- | --- | --- | --- |
| NCBI Datasets CLI | 18.30.1 in the historical full-run manifest; 18.44.1 in the current controller environment and the 2026-12-25 study-branch preflight | NCBI identifies the Datasets software as a U.S. Government Work/public-domain software. [NCBI license](https://github.com/ncbi/datasets/blob/master/LICENSE.md). | Preserve the CLI-version discrepancy in provenance; cite NCBI and frozen assembly accessions. Recheck the license file corresponding to the exact release. |
| BLAST+ | 2.16.0 | NCBI software; consult the exact NCBI distribution/license notes for the release. | Keep NCBI attribution and exact executable banner/version where recorded. Do not treat the software terms as the same as the database/data terms. |
| HMMER | 3.4 observed in full-run output; 3.4 in controller env | BSD 3-Clause for HMMER; Easel and bundled third-party code carry their own notices. [HMMER license](https://github.com/EddyRivasLab/hmmer/blob/master/LICENSE). | Include HMMER and Easel notices; inspect bundled third-party components before redistributing any compiled binary. |
| DIAMOND | 2.1.12.166 observed in full-run output; 2.1.12 in sequence env | Confirm the license in the exact source/binary release bundle before redistributing. | The workflow downloads/uses the tool; keep the version evidence and include upstream license text if distributing the binary. |
| MCScanX | Upstream commit `80282092163088f1315e5bc9d45707771f30287d`; REACTR patch `dag-score-vector-bounds-v1` | BSD 2-Clause. [Pinned upstream repository](https://github.com/wyp1125/MCScanX) and [LICENSE](https://github.com/wyp1125/MCScanX/blob/master/LICENSE). | Preserve BSD notice and the REACTR patch description. The original study run predates the patch; the controlled benchmark used the patched build. |
| FlashFry | 1.15 | GNU GPL-3.0-or-later, as stated by its [upstream license file](https://github.com/mckennalab/FlashFry/blob/main/license.txt). | Setup downloads the upstream JAR. If redistributing the JAR or a derivative, meet GPL source/notice obligations for the exact 1.15 release and retain the license. |
| Primer3 | 2.6.1 | GNU GPL version 2 in the [upstream LICENSE](https://github.com/primer3-org/primer3/blob/main/LICENSE). | Preserve GPL-2.0 license and source/notice obligations if the binary is redistributed. |
| IQ-TREE | 3.0.1 pin | GNU GPL version 2. [Official project statement](https://www.iqtree.org/about/) and [upstream repository](https://github.com/iqtree/iqtree2). | Preserve GPL-2.0 notices and ensure the exact binary/source distribution and build dependencies are covered. |
| MUSCLE | 5.3 pin | Upstream MUSCLE v5 source is GNU GPL version 3. [Upstream LICENSE](https://github.com/rcedgar/muscle/blob/main/LICENSE). Earlier MUSCLE versions had different terms; do not apply old MUSCLE license statements to v5. | Preserve GPL-3.0 notice and source correspondence for v5.3. |
| KaKs_Calculator 2 | 2.0.1 | Bioconda recipe identifies GPL-3.0-or-later. [Bioconda recipe metadata](https://bioconda.github.io/recipes/kakscalculator2/README.html). | Keep the exact recipe/version metadata and GPL license text with the release. |
| Pfam | 39.0 database release | Pfam documentation states the database is CC0. [Pfam license documentation](https://pfam-docs.readthedocs.io/en/latest/pfam.html). | Confirm that the frozen Pfam 39.0 archive carries the same terms; preserve its release checksum and cite Pfam. Keep database licensing distinct from HMMER software licensing. |
| OrthoDB | v11.0 | The study reference documentation attributes OrthoDB v11 to CC BY 3.0. | Preserve attribution to Kuznetsov et al. (2023), DOI 10.1093/nar/gkac996, source/API provenance and checksums. Verify the exact archived subset's license/attribution file in the permanent raw archive before release. |
| MEME Suite | 5.5.9 declared in annotation environment; exact executable version not captured in historical full-run manifest | The official MEME Suite copyright notice grants use/copy/modify/distribute for educational, research and non-profit purposes; commercial use requires a separate agreement. [Official copyright terms](https://meme-suite.org/meme/doc/copyright.html). | This is a material usage restriction. Confirm the intended use is within the license and include the exact notice; do not imply unrestricted commercial use. The run-time version remains unobserved. |
| DeepLoc2 | Separate access required; not enabled in default main DAG | Access/use is subject to separate DTU terms and permissions. | Keep disabled from default installation and do not redistribute weights/code/access tokens without authorization. |
| EMBOSS, GMAP, bedtools, SAMtools, GFF utilities | Pinned packages in controller/analysis environments | Terms differ by project/package and may include GPL or other licenses. | Verify exact Conda package license metadata and upstream license texts for the resolved versions; include all required notices. |

## Other direct Python/controller dependencies

The controller environment also declares Python 3.12.10, Snakemake 8.25.5, mamba 2.1.1, Biopython 1.85, pandas 2.3.3, PyYAML 6.0.3, gffutils 0.13, bcbio-gff 0.7.1, matplotlib 3.10.8, pygenomeviz 1.6.1 and dna-features-viewer 3.1.5. Development/validation dependencies are in `dev/requirements-dev.txt`. Exact license texts/attribution for every resolved package and transitive dependency have not been inventoried in this working tree.

## Dataset and archive boundaries

- NCBI assembly data and third-party annotations can carry source-provider notices even where NCBI software itself is public domain. Retain assembly accessions, provider/source metadata, file checksums and any included README/license files.
- OrthoDB v11 data need attribution under the stated CC BY 3.0 terms; do not omit the source/version and article citation when redistributing tables derived from the reference.
- Pfam HMM files are database data; do not conflate their CC0 statement with the HMMER software license.
- Do not add large third-party binaries or database archives to the source repository or container unless their license, packaging and redistribution conditions have been reviewed. The current container is intended to contain REACTR code/runtime, not NCBI genomes, Pfam, FlashFry, MCScanX or DeepLoc2 assets.

## Required release artifact

Before tagging a public software release, produce a version-specific inventory that includes:

1. Exact source commit, container image digest and build provenance.
2. Resolved Conda/pip package list (including transitive dependencies), version, source URL/channel, license field and package checksum.
3. Copies of every required upstream LICENSE/COPYING/NOTICE file for redistributed code/binaries.
4. Database/data license and attribution notes for the exact frozen release files.
5. A list of optional/restricted tools and features excluded from the default install.
6. A concise `THIRD_PARTY_NOTICES` file and machine-readable SBOM (SPDX and CycloneDX). The main-branch container run #51840633775 successfully generated both formats for image digest `sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f` (source commit `713dcd6`). The retained Actions artifacts and payload checksums are listed in the release provenance ledger; they are temporary and must be copied into the final versioned release package. The SBOM covers packages detected in the image only, not optional tools and external databases installed separately.

**Status:** Preliminary source-level review only; licensing is not cleared. A release-commit image SBOM has now been generated for main commit `713dcd6d5b19afcba165cce6740f6b1554201630` in workflow #51840633775. The immutable image is `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`. SPDX contains 283 package records (273 have `licenseConcluded: NOASSERTION`, 106 have `licenseDeclared: NOASSERTION`, and 96 have both); CycloneDX contains 3,141 components, including file-level components. The Actions artifacts are #17869852737 (SPDX ZIP SHA-256 `b661b92b8e0949abcecdc0bc8624a5f5fe80af3d864f376b14684de457458fce`) and #17868954904 (CycloneDX ZIP SHA-256 `8dbf56e512368a5a6b1225fadd543988c2ae844403b3ee130792352ca8b81050`), retained until 2027-03-25. This is an image inventory for one exact source revision—not clearance of unresolved package licenses, optional tools, or databases. The full component/transitive license review remains open in Issue #93.
