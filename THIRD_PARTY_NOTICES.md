# Third-party notices (preliminary)

REACTR's own source code is distributed under the [MIT License](LICENSE). The following table is a preliminary index of upstream software and data terms for components referenced by the current workflow configuration or study. It is **not** a complete bill of materials, a legal opinion, or proof that every package in a resolved environment has been audited. Follow the exact upstream license and preserve notices when redistributing binaries or derived works.

| Component | Version used or declared | Upstream terms / notice | Source |
| --- | --- | --- | --- |
| NCBI Datasets CLI | 18.30.1 recorded in the historical full-study manifest; 18.44.1 pinned in the current controller environment and reported by the 2026-12-25 study-branch preflight | U.S. Government Work / public domain software notice; cite NCBI. | [NCBI Datasets LICENSE.md](https://github.com/ncbi/datasets/blob/master/LICENSE.md) |
| HMMER | 3.4 observed | BSD 3-Clause; Easel and bundled components carry separate notices. | [HMMER LICENSE](https://github.com/EddyRivasLab/hmmer/blob/master/LICENSE) |
| MCScanX | Pinned upstream commit 80282092163088f1315e5bc9d45707771f30287d; patched for benchmark run | BSD 2-Clause. Retain upstream notice; document REACTR patch. | [MCScanX LICENSE](https://github.com/wyp1125/MCScanX/blob/master/LICENSE) |
| FlashFry | 1.15 setup pin | GPL-3.0-or-later; source/distribution obligations apply if the JAR is redistributed. | [FlashFry license.txt](https://github.com/mckennalab/FlashFry/blob/main/license.txt) |
| Primer3 | 2.6.1 declared | GNU GPL v2. | [Primer3 LICENSE](https://github.com/primer3-org/primer3/blob/main/LICENSE) |
| IQ-TREE | 3.0.1 declared | GNU GPL v2. | [IQ-TREE license information](https://www.iqtree.org/about/) |
| MUSCLE | 5.3 declared | GNU GPL v3 for MUSCLE v5; do not apply historical MUSCLE v3 public-domain statements to v5. | [MUSCLE v5 LICENSE](https://github.com/rcedgar/muscle/blob/main/LICENSE) |
| KaKs_Calculator 2 | 2.0.1 declared | Bioconda package recipe identifies GPL-3.0-or-later. | [Bioconda package metadata](https://bioconda.github.io/recipes/kakscalculator2/README.html) |
| MEME Suite | 5.5.9 declared in annotation environment; exact historical run executable not captured | Official terms permit educational, research and non-profit uses; commercial products/uses require a separate agreement. | [MEME Suite copyright/terms](https://meme-suite.org/meme/doc/copyright.html) |
| Pfam | 39.0 frozen database | Pfam documentation states CC0; verify the exact archived Pfam 39.0 release bundle and attribution instructions. | [Pfam license documentation](https://pfam-docs.readthedocs.io/en/latest/pfam.html) |
| OrthoDB | v11.0 frozen pilot reference | Study provenance records CC BY 3.0; cite Kuznetsov et al. (2023) and preserve attribution. | [OrthoDB v11 paper](https://doi.org/10.1093/nar/gkac996) |
| Biopython | 1.85 dependency pin | Biopython License Agreement; some files are dual-licensed BSD-3-Clause. | [Biopython LICENSE](https://github.com/biopython/biopython/blob/master/LICENSE.rst) |
| DeepLoc2 | Not installed by default; separate access | Separate access/license conditions apply. | Do not bundle weights or credentials without permission. |

## Legacy JEMBOSS Java components detected in the 8136107 image

The image SPDX records 13 JARs in the EMBOSS/JEMBOSS installation. Version-matched third-party evidence currently identifies Activation Framework 1.0.2 under Sun's source/binary redistribution grant (copyright/condition/disclaimer retention and no endorsement), JAX-RPC 1.1 under Apache-2.0, Jakarta Regexp 1.2 under Apache-2.0, and Log4j 1.2.8 under Apache-2.0. WSDL4J 1.5 is provisionally mapped to CPL-1.0 based on the WSDL4J 1.5.1 release family, pending exact archive confirmation. JalviewLite/Applet is described as GPL in the original Jalview 2 paper, but the SBOM has no version for the bundled applet, so its exact GPL version and notice still need confirmation. The exact list, paths, sources and outstanding checks are in [the SPDX trace table](docs/optional_tools_and_licenses.md#exact-jar-identities-and-licensing-status).

JavaMail 1.3.2, SAAJ 1.2, servlet 2.3.1, JEMBOSS.jar and resources.jar remain unresolved at the exact-artifact level. The Sun notice inventory lists JavaMail 1.3, 1.3.1 and 1.3.3 but not 1.3.2; do not assume the adjacent-version terms apply without inspecting the installed JAR. Likewise, licenses for the JAX-RPC and Servlet **specifications** are not substitutes for the binary component terms. Retain this distinction when assembling final notices.

## NCBI EDirect Go modules detected in the controller image

The historical SPDX scanner found 17 unique Go module identities repeated across three EDirect executables: `rchive.Linux`, `transmute.Linux` and `xtract.Linux` (51 raw records). NCBI's EDirect documentation identifies these as the Go utilities in the EDirect suite. Fifteen third-party Go modules have version-matched upstream LICENSE evidence: seven MIT, five BSD-3-Clause, two BSD-2-Clause and one Apache-2.0. The remaining `eutils` and `command-line-arguments` records are the EDirect main/source module identifiers. Bioconda's current `entrez-direct` recipe declares the parent package Public Domain, but the 8136107 SBOM does not record the installed EDirect parent package version/build; do not infer that it was the current recipe version. The module versions, exact upstream license links and distinction between the 51 records and 17 identities are in [the detailed SPDX trace](docs/optional_tools_and_licenses.md#spdx-noassertion-trace-8136107).

These identifications narrow the review, but the final release must retain the license texts and confirm them against the exact EDirect source/binary release resolved in the final Conda environment. The current public-domain recipe and release notes are corroborating sources, not a substitute for the missing historical package version.

## Additional JEMBOSS dependency findings

In addition to the dual-`NOASSERTION` queue, the installed `lib/axis` directory includes Commons Discovery 0.2-dev and Commons Logging 1.0.3. Version-matched Oracle third-party inventories list Commons Discovery 0.2 and Commons Logging 1.0.3 under Apache-2.0. The installed Commons Discovery metadata says `0.2-dev`, so correspondence to the archived 0.2 release is strong but not yet proven for that development build. Commons Logging's SPDX conclusion remains an opaque `LicenseRef`, so reconcile it with the exact installed archive and retain the matching LICENSE/NOTICE text. These two package records are not part of the 96 dual-`NOASSERTION` residual. The detailed component-level evidence and limitations are in [the license review](docs/optional_tools_and_licenses.md#additional-embossjemboss-axis-dependencies-outside-the-96-record-noassertion-cohort).

JEMBOSS itself is built from EMBOSS/JEMBOSS source rather than being a third-party Java dependency; the local JAR has a GPL-2 top-level license and sampled source files include both GPL-2-or-later and LGPL-2-or-later headers, so the complete source-level file/notice review remains required. `resources.jar` is generated from EMBOSS substitution matrices and needs data-file attribution review. Neither generated artifact should be counted as an independent external Java library. Axis 1.2RC1 and its companion JARs remain subject to exact release archive and embedded notice checks.

## EMBOSS 6.6.0 package and JavaMail component boundary

The pinned Bioconda EMBOSS 6.6.0 recipe declares the parent package as GPL-2.0-only and pins the EMBOSS 6.6.0 source archive SHA-256 \`7184a763d39ad96bb598bfd531628a34aa53e474db9e7cac4416c2a40ab10c6e\`. Its source tree also installs a JEMBOSS Java client and separately bundled JARs. The EMBOSS 6.6.0 JEMBOSS library README identifies \`mail.jar\` as JavaMail 1.3.2. The Sun JavaMail 1.3.2 supplemental binary terms constrain redistribution to an unmodified binary bundled solely to run a qualifying Java application and impose additional notice/license/indemnity conditions; source is not freely redistributable under those terms. See [the detailed exact-source/license audit](docs/optional_tools_and_licenses.md#exact-emboss-660-conda-source-and-included-java-payload) and the [version-specific Sun notice](https://websites.umich.edu/danno/symantec/NetBackup_3rdpartyattributions.pdf#page=182).

REACTR uses the EMBOSS \`primersearch\` CLI, not JEMBOSS/JavaMail. [PR #149](https://github.com/natlee-the-anteel/reactrv1.0/pull/149) proposes to omit the unused JEMBOSS directory from OCI/Apptainer builds while keeping the CLI. Until that PR passes and a fresh SBOM verifies the result, do not state that the released image excludes those JARs. Native Conda installations continue to obtain the upstream EMBOSS package separately and are not changed by the container-only proposal. This is a redistribution risk assessment, not a finding that the upstream package is unlawful.

## Still required for a release

- Resolve exact Conda/pip packages for the final release image, including transitive dependencies, package source/channel, license metadata and checksums.
- Retain the actual LICENSE/COPYING/NOTICE files shipped with the exact resolved artifacts, including Easel/HMMER bundled components and all other dependencies.
- Review EMBOSS, GMAP, bedtools, SAMtools, gffutils, bcbio-gff, pandas, PyYAML, matplotlib, pygenomeviz, dna-features-viewer, Snakemake, mamba, and all transitive dependencies.
- Confirm the exact MEME Suite terms for the package/release used and the intended use. A declared Conda pin is not proof of the exact version in the historical full-study environment.
- Confirm the license/attribution files accompanying the exact OrthoDB and Pfam data archives and the frozen NCBI assembly packages.
- [x] Run SPDX and CycloneDX generation successfully for main commit `713dcd6d5b19afcba165cce6740f6b1554201630` in workflow #51840633775. Exact image digest: `sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`. SPDX artifact #17869852737 (283 package records; 273 `licenseConcluded=NOASSERTION`, while 106 have `licenseDeclared=NOASSERTION`; 96 have both); CycloneDX artifact #17868954904 (3,141 components). Payload and archive checksums plus expiry are recorded in `docs/release_provenance_ledger.md`.
- [ ] Preserve these exact SBOM files, source-image digest and build metadata in a durable semantic release before Actions artifact retention expires; rerun for the final semantic-release commit.
- [ ] Complete the separate optional-tool/database and transitive license review, including all upstream notices and restrictions; SBOM generation is inventory only, not license approval.

## Later image inventory snapshot (source commit 8136107)

A later immutable `linux/amd64` image for source commit `8136107fbe14d758cfaa4f5fefb6045170bc6297` was built and digest-smoke-tested in workflow [#51872826812](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51872826812). Its digest is `sha256:55e35cd9b23d54ad216709f085b31c95a16c8b934fb624fca1143b9a8c980531`. Its SPDX artifact #17882397518 contains 285 package records: 275 `licenseConcluded=NOASSERTION`, 106 `licenseDeclared=NOASSERTION`, and all 285 copyright fields are `NOASSERTION`. The CycloneDX artifact #17882233162 contains 3,151 components, 2,962 without a license field (including file-level components).

The SPDX package-level residual has 96 records in which both license fields are `NOASSERTION`; those reduce to 57 distinct `(name, version, purl)` identities (48 with a PURL and nine without). This residual includes one record for the OCI image itself and several scanner detections of executable files vendored inside installed packages. It is not a count of 57 verified third-party projects. The full source-path trace and grouped review queue are in [the optional-tools/license review](docs/optional_tools_and_licenses.md#spdx-noassertion-trace-8136107).

The digest, SPDX and CycloneDX artifacts for `8136107` are temporary Actions artifacts with expiry 2027-03-26. Their checksums and the source-revision boundary are recorded in `docs/release_provenance_ledger.md`. This is a historical image preceding PR #140; a final-release image/SBOM rebuild is still required. The residual queue is not license clearance.

The current [optional-tools/license review](docs/optional_tools_and_licenses.md) records the known restrictions and outstanding review work. The 713dcd6 and 8136107 SBOMs are historical inventories, not the final release SBOM. Licensing is **not yet fully cleared** for a public release.
