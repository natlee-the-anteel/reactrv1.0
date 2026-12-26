# REACTR version and archive provenance ledger

**Audit snapshot:** 2026-12-26  
**Repository revision inspected:** 86e37e40d4907c8124e09098f07b757e43fc2660 (current main after PRs #137, #138 and #140; PRs #142 and #144 are still open and not included)  
**Purpose:** distinguish the software version tag, historical workflow source revisions, result archives, container image/SBOMs and Zenodo citation records. Matching filenames or DOI strings do not prove that artifacts represent the same source revision.

## Version status

| Item | Verified state | Interpretation |
|---|---|---|
| Published semantic release | GitHub Release v1.0.0, published 2026-01-19 23:01:46 UTC | This is the one published semantic version tag found among the 24 current Git tag refs. |
| v1.0.0 source | Tag resolves to commit c3488876f21627c69ed835a97d08080d1099fafb | The tagged commit is not the present post-review main commit. |
| v1.0.0 assets | No manually attached release assets | GitHub exposes generated source archives, but the release has no separately attached, checksum-listed software bundle or container image. |
| Citation file at v1.0.0 | CITATION.cff is absent at that tag (repository contents lookup returned 404). | The present citation metadata was not included in the original January release. |
| Citation file first added | Commit 82f3773b75f0a4bc284cc0319ddcfbe5dca52155, 2026-07-04 | The CFF was introduced months after the tag's date-released. |
| Current CFF DOI | 10.5281/zenodo.18306541 | The DOI text was last changed 2026-12-24. The commit diff shows the previous value was 10.5281/zenodo.1830654 (missing the final digit). |
| Current CFF release date | 2026-01-19 | This matches the GitHub v1.0.0 release date, but does not demonstrate that the live Zenodo record contains that tag or commit. |
| Second cited DOI | 10.5281/zenodo.21432121 | It is mentioned in current documentation as coming from a 23 October README snapshot. No corresponding 23 October README commit was found in the default-branch README path history; the snapshot's file hash, source commit and DOI role are not currently recorded. |
| v2 draft release entry | Draft entry titled reactrv1.2, no assets; no Git ref refs/tags/v2 exists | It is not a published semantic version and must not be cited as one. |
| Current main at audit | 86e37e40d4907c8124e09098f07b757e43fc2660 | Includes merged PR #137 (CDS quarantine), #138 (provenance reconciliation) and #140 (MCScanX marker fix). PR #142 (makeblastdb correction) and PR #144 (runtime provenance) are still pending. It is not identified by the existing v1.0.0 tag. |

The CFF DOI was corrected from 10.5281/zenodo.1830654 to 10.5281/zenodo.18306541 in commit [c2c5210](https://github.com/natlee-the-anteel/reactrv1.0/commit/c2c521065437849ba659a52c605c2b1c8e3b4a0d). This establishes what the repository changed, not that the destination record corresponds to the exact source archive. The live Zenodo API metadata could not be retrieved in this audit environment. The maintainer has reported that the DOI resolves; the archive metadata and content still need to be matched.

**Release decision:** do not move or overwrite v1.0.0, do not publish the draft v2 entry, and do not assign the next semantic tag yet. Decide the next version only after the final feature/fix scope is frozen and a new exact-commit release package is built. Keep the existing evidence tags intact.

## Workflow source revisions and durable result archives

| Evidence package | Source/run | Durable GitHub release | Published asset SHA-256 |
|---|---|---|---|
| Full Arabidopsis–rice workflow | Run #51241420309; source commit 1e9e0d17b9a357dac9a4b14425139aa04ea67a1a; 2,456/2,456 Snakemake steps | [reactr-study-run-51241420309-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1) | Split Zstandard archive: part-aa f23e26c2da60a108a0a9a2b8f351fbaca4846dcdb9e7b3bc8e6e892e4d06e227; part-ab 28e5e24d3117ce327892120f5d8e9e703c45d6df33c0de9ce12d1ba28e8f4da5; part-ac 99a5aa648afb57af2f14d87da992783de1c38c6fbdd9b1561e79323630e883c |
| Compact study evaluation / CDS crosswalk | Archive workflow #51473356590; release commit bc9ec2523e12ac79a17fc9492bcaeb210bfe0939 | [reactr-study-evaluation-51241420309-1-workflow-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590) | reactr-study-evaluation-51473356590.tar.zst.part-aa: 5bc5d4fb53b379c7d1dd8b3bd97bc27870ecfcb410ffcd4b866db1cd5c5da57c |
| OrthoDB v11 evaluation | Final documented archive attempt #51473356590; release commit bc9ec2523e12ac79a17fc9492bcaeb210bfe0939 | [reactr-orthodb-evaluation-51241420309-1-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51473356590) | reactr-orthodb-v11-evaluation.tar.gz: 9f9d9d5c2375018590311ec734fd5f0b10d49d1901b2c3ff787b6883ff34f238; sidecar SHA: 11582f4eae1168f001fcd88d4316290ca0a72eacaa0d8838f68890f91e8fc878 |
| OrthoDB v11 raw API freeze | Archive workflow #51658154662; release commit 1ed53342eb2b1ea36a1a8a9de931a3284132ac5a; 61/61 API payloads verified | [reactr-orthodb-v11-raw-51658154662-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1) | orthodb-v11-raw.tar.zst: 1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd; sidecar SHA: 49795444a064e6d3533307ab6be23b362cf06cb6b762c6ed5402ffeab385fbc3 |
| Controlled 1/5/20-family benchmark | Run #51492873066; benchmark source commit c270ec0dc9923c104bb9ebb516c0866c1867ffc3 | [reactr-benchmarks-51492873066-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1) | reactr-benchmarks-51492873066.part-aa: d5d38e37c8b3304cecae1dde22eecb1407a51048a6aa778534ede7444c1ccd4a |

The full-study and benchmark source revisions are different. The benchmark archive is a separate package and not a re-run of the full study at the benchmark commit. The three OrthoDB evaluation attempts (51470064884, 51470079591, 51473356590) remain preserved as distinct releases; publication-facing material now points to the later 51473356590 release. The earlier attempts are historical and must not be presented as byte-identical to the later archive.

### Important benchmark checksum distinction

The ZIP checksum fb7f46bbbe9fea9fa5b8f4868033f5341c7ba2abec7d1f3ce5e6278edf0d873d is the GitHub Actions artifact ZIP for large-workload replicate 3 (artifact #17756633455), as recorded in benchmark-evidence-manifest.json. It is not the published benchmark Release asset checksum. The Release API reports the Release asset checksum as d5d38e37c8b3304cecae1dde22eecb1407a51048a6aa778534ede7444c1ccd4a.

## DELLA / blueberry diagnostic run (incomplete)

The frozen Arabidopsis–*Vaccinium darrowii* DELLA run [#51868740379](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379) executed source commit `417255a4cda1caf65e6188cf030ad0fef655ac0a` (after PR #137, before the documentation-only PR #138). Its preflight retrieved the frozen assemblies `GCA_000001735.2` (Arabidopsis; TaxID 3702) and `GCA_020921065.1` (*V. darrowii*; TaxID 229202), and parsed the published DELLA supplement for Zhou et al. (2024), DOI 10.1186/s12864-024-10721-4.

The 40-step `LoadDatasets.smk` DAG stopped after 24 steps at `LoadDatasets_modules/05_proteome_prep.smk::make_proteome_db`. BLAST+ 2.16.0 rejected the unsupported `-num_threads` option passed to `makeblastdb` (`Error: Unknown argument: "num_threads"`). MainPipeline passes 1 and 2 were not reached. This is a workflow invocation defect, not evidence that the datasets or the DELLA proteins failed sequence validation. The corrective code and whole-workflow regression test are tracked in [Issue #141](https://github.com/natlee-the-anteel/reactrv1.0/issues/141) / [PR #142](https://github.com/natlee-the-anteel/reactrv1.0/pull/142); keep the biological case-study acceptance gate open until a fresh complete run passes.

The independent published-protein crosswalk ran after the loader stopped and completed with **PASS**. Each Table S1 sequence had one exact unique match in the 34,806-record target proteome and mapped to one unique gene through the GFF3 hierarchy:

| Published protein | Published locus | Target protein | Target gene | Reference sequence | Coordinates (1-based, inclusive) | Strand |
|---|---|---|---|---|---|---|
| VdDELLA1 | Vadar_g43345 | KAH7834344.1 | gene-Vadar_015073 | CM037152.1 | 8,550,901–8,552,586 | + |
| VdDELLA2 | Vadar_g19556 | KAH7851477.1 | gene-Vadar_012174 | CM037158.1 | 2,310,817–2,312,562 | + |
| VdDELLA3 | Vadar_g25664 | KAH7850284.1 | gene-Vadar_030397 | CM037157.1 | 34,175,947–34,177,572 | − |

The archived Table S1 lengths are 561/581/541 aa, whereas Table 1 reports 562/582/542 aa; the crosswalk intentionally uses the actual supplement sequences and records both reported lengths. The supplement workbook MD5 is `d1d59ab93b7b574dab328d89912562a0`, SHA-256 `d2d909e3e45b890b3111c301b34e700a38d4e515b41975d72e928111d08efd9c`.

CDS reconstruction outputs were generated. Base-species conflicts were quarantined rather than orientation-guessed: three strand-conflict identifiers (BAA84409.1, DAB41492.3, DAB41493.3) and one out-of-reference coordinate identifier (DAB41494.3). Both target conflict reports were empty. Protein-level records were retained separately; these are CDS exceptions, not exclusions of the protein candidates.

The diagnostic Actions artifact is [#17884635545](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17884635545), 289,123,853 bytes, scheduled to expire **2027-03-26**. The downloaded ZIP SHA-256 is `6a8a856ac45502b75ce9ede57686daafa5e7b4a533fde8756ff5f609e68bf6d2`. It contains the preflight source material, downloaded genomes/proteomes/annotations, CDS FASTAs and conflict reports, crosswalk TSV/JSON/status and Snakemake logs. Core source-data SHA-256 values recorded in the run manifest include base genome `d16545e096ed7d14bd43a5dfc1b1ea7129f3d04bb25203fe026798e3e3dfb64e`, base GFF3 `00a4b0b69c7ecf653f8690eba1a0655c5e0242c6e7722999b578e536a754d722`, base proteome `21c69a379492a5e3bae157ba0ce08deb9fcc89a90b69cfe2968df196049127bb`, target genome `5d241e032981ebd22955c13103a59af383c31031237c53e5b99ca9e4e1165fd3`, target GFF3 `731074b6abe8abc7cce72358d63864aa1f04a4e56603963a0f3155df42324cdb`, and target proteome `56fd558e696244be4c70a3963e5ff86eee8d766aaf38fde53ef7e845c7100eb7`.

The run manifest itself has a known runtime attribution defect: it records Python 3.14.4 from the runner's unqualified interpreter, while the controller runtime record says Python 3.12.10; its MEME probe also checked the controller even though MEME is installed in the separate annotation rule environment (declared pin 5.5.9). [Issue #143](https://github.com/natlee-the-anteel/reactrv1.0/issues/143) / [PR #144](https://github.com/natlee-the-anteel/reactrv1.0/pull/144) track correction. Do not treat the existing manifest's `python` or MEME field as accurate runtime provenance until a corrected run confirms them.

## Container and software inventory provenance

- The historical pre-Computer-Note OCI image was built from commit `b2146a3f294e603ed59ca55b7d66eecb26dc31ff`, digest `sha256:1f614ca9ae9d7f4b1c127d11985ed7144b87103a1101c6374a8b84a82d7fb6d6`. It remains a historical image and must not be cited as an image for main `713dcd6` or the later main revision `86e37e4`.
- The post-PR #131 main-branch container workflow **did complete successfully** for source commit `713dcd6d5b19afcba165cce6740f6b1554201630` in run [#51840633775](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633775). The immutable image is `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`, for `linux/amd64`. This is not the current main image and does not include PR #136 or pending PR #137.

- A later main-branch container build [#51872826812](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51872826812) succeeded for source commit `8136107fbe14d758cfaa4f5fefb6045170bc6297`, after PR #138 but before PR #140. Its published immutable `linux/amd64` image is `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:55e35cd9b23d54ad216709f085b31c95a16c8b934fb624fca1143b9a8c980531`; the digest-based smoke test passed. This is the most recent image with a verified digest in this ledger, but it is **not** built from the current main revision `86e37e40` and is not the final release image.
- Digest manifest artifact #17881639664: ZIP SHA-256 `3a707efd63d804a60737bdc1034c4cf51e43c02a7f5c28dcbd1042abb43113f1`; contained `image-digest.json` SHA-256 `68a05709a7f2e49bacf5899012b9fd37164b18e598c1e6f04342129336ab208b`.
- SPDX artifact #17882397518: ZIP SHA-256 `20f84554c8f7938e06a6be22947a649a82d3185d89531f123ab0f5e3904e53af`; payload SHA-256 `dfcee1e1703883319019ff8379dc837c01af046783478de93a4feaeaa3b173b7`. It contains 285 package records, of which 275 have `licenseConcluded=NOASSERTION`, 106 have `licenseDeclared=NOASSERTION`, and all 285 have `copyrightText=NOASSERTION`. Fifty-seven distinct `(name, version, purl)` identities have both license fields set to `NOASSERTION` (48 with a purl, nine without); this includes the OCI image's own package record and is a tracing queue, not a count of confirmed third-party projects. The two additional package identities compared with the 713dcd6 build are openpyxl 3.1.5 and et-xmlfile 2.0.0, both with MIT declared.
- CycloneDX artifact #17882233162: ZIP SHA-256 `cee0276cf9be5759a9bef46e80392f9a86bc6265fd09a36411afd08e9dc686da`; payload SHA-256 `5e4344fe38f8b7eef76a10a0214fb189efb20cd31a652f32ea68f11707a7d43d`. It contains 3,151 components, 2,962 without a license field. The set includes file-level components and should not be compared directly with SPDX package totals.
- The digest, SPDX and CycloneDX artifacts for commit `8136107` are temporary GitHub Actions artifacts scheduled to expire **2027-03-26**. They are not durable release assets, do not cover PR #140 or later changes, and do not constitute license clearance. Rebuild and preserve the image and both SBOMs after the final source revision is frozen.
- The digest manifest is artifact #17870276887 (ZIP SHA-256 `12bace08e1f45e1d2ce4e64e219abc213d0e20b69542b816e2292b0269ae2acb`; contained `image-digest.json` SHA-256 `74c2ccaf249a4afca4b02c950c50a73a141328db7c6b68f77841997cfcaaa31b`).
- SPDX 2.3 is artifact #17869852737 (ZIP SHA-256 `b661b92b8e0949abcecdc0bc8624a5f5fe80af3d864f376b14684de457458fce`; 4,103,927-byte JSON payload SHA-256 `27990da71a2a6bbb63ea64f091c4599923514cd3fb071b46a6b5b8259a4772ac`). It contains 283 package records. `licenseConcluded=NOASSERTION` for 273/283; `licenseDeclared=NOASSERTION` for 106/283; 96 records have both fields `NOASSERTION`. The other 177 records have a non-`NOASSERTION` declared-license expression, but these expressions include broad/multiple alternatives and non-SPDX `LicenseRef` terms, so they are evidence for review rather than license clearance. All 283 package records have `copyrightText=NOASSERTION` and `downloadLocation=NOASSERTION`.
- CycloneDX 1.6 is artifact #17868954904 (ZIP SHA-256 `8dbf56e512368a5a6b1225fadd543988c2ae844403b3ee130792352ca8b81050`; 1,621,547-byte JSON payload SHA-256 `26f59330dd930b44062b2e86fc5967421f9a5e29c093c787b871cd89a4d71aa2`). It contains 3,141 components; 2,954 have no `licenses` field. This includes file-level components and should not be compared directly with the SPDX package count.
- All three workflow artifacts for the `713dcd6` image are temporary GitHub Actions artifacts, currently scheduled to expire on **2027-03-25**. They are not a durable software release archive. Preserve the original files and build metadata in a versioned release package after the final source revision is fixed; do not substitute these older artifacts for SBOMs generated from the final commit.
- The SPDX and CycloneDX inventories are image scans, not complete inventories of optional tools, external datasets/databases, or assets installed separately. The 273 SPDX `licenseConcluded` values do not mean 273 packages have no declared-license metadata; conversely, the declared-license expressions do not constitute a completed legal compatibility review.

Observed full-study versions include Python 3.12.10, Snakemake 8.25.5, HMMER 3.4 and DIAMOND 2.1.12. The historical full-study manifest reports NCBI Datasets CLI 18.30.1; the current controller environment pins 18.44.1, and the 2026-12-25 study-branch assembly preflight reports 18.44.1. Treat 18.30.1 as the version recorded for that historical study run, not as the current controller pin. The historical MEME executable version was not captured; 5.5.9 is a declared pin, not proof of the version actually run.

## Remaining release gates

1. Finish the DELLA case study and larger randomized OrthoDB / independent-comparator evaluation; pin the exact source revision and input bundle for those results.
2. Inspect Zenodo live metadata for both DOI candidates; establish which is concept DOI versus version DOI (if applicable), then verify its source commit, files, checksums and license. Also recover/hash the 23 October README snapshot if it is still considered authoritative.
3. Complete component-level license/attribution review for enabled and optional tools, external databases and transitive dependencies. Do not equate MIT licensing of REACTR's own code with permission to redistribute every dependency/database.
4. Complete and archive the exact final main commit's OCI image, digest-based smoke test, SPDX and CycloneDX SBOMs.
5. Create one final release manifest that binds the semantic tag, immutable source commit, workflow/config/input manifests, output archives, OCI digest, SBOM checksums, license notices and the correct Zenodo record.
6. Only then publish a new semantic software release and update CITATION.cff with the verified version DOI / concept DOI fields as appropriate.

No final semantic software release is being created by this audit because those gates are not yet met.
