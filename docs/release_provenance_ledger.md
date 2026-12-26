# REACTR version and archive provenance ledger

**Audit snapshot:** 2026-12-25  
**Repository revision inspected:** 60f1aee84ec9d4975ff8383df476506293c659ea (merge of PR #136; DELLA PR #137 is still open and unmerged)  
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
| Current main at audit | 60f1aee84ec9d4975ff8383df476506293c659ea | Includes PR #136; the pending DELLA changes in PR #137 are not part of this main revision. It is not identified by the existing v1.0.0 tag. |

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

## Container and software inventory provenance

- The historical pre-Computer-Note OCI image was built from commit `b2146a3f294e603ed59ca55b7d66eecb26dc31ff`, digest `sha256:1f614ca9ae9d7f4b1c127d11985ed7144b87103a1101c6374a8b84a82d7fb6d6`. It remains a historical image and must not be cited as an image for main `713dcd6` or the later main revision `60f1aee`.
- The post-PR #131 main-branch container workflow **did complete successfully** for source commit `713dcd6d5b19afcba165cce6740f6b1554201630` in run [#51840633775](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633775). The immutable image is `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`, for `linux/amd64`. This is not the current main image and does not include PR #136 or pending PR #137.
- The digest manifest is artifact #17870276887 (ZIP SHA-256 `12bace08e1f45e1d2ce4e64e219abc213d0e20b69542b816e2292b0269ae2acb`; contained `image-digest.json` SHA-256 `74c2ccaf249a4afca4b02c950c50a73a141328db7c6b68f77841997cfcaaa31b`).
- SPDX 2.3 is artifact #17869852737 (ZIP SHA-256 `b661b92b8e0949abcecdc0bc8624a5f5fe80af3d864f376b14684de457458fce`; 4,103,927-byte JSON payload SHA-256 `27990da71a2a6bbb63ea64f091c4599923514cd3fb071b46a6b5b8259a4772ac`). It contains 283 package records. `licenseConcluded=NOASSERTION` for 273/283; `licenseDeclared=NOASSERTION` for 106/283; 96 records have both fields `NOASSERTION`. The other 177 records have a non-`NOASSERTION` declared-license expression, but these expressions include broad/multiple alternatives and non-SPDX `LicenseRef` terms, so they are evidence for review rather than license clearance. All 283 package records have `copyrightText=NOASSERTION` and `downloadLocation=NOASSERTION`.
- CycloneDX 1.6 is artifact #17868954904 (ZIP SHA-256 `8dbf56e512368a5a6b1225fadd543988c2ae844403b3ee130792352ca8b81050`; 1,621,547-byte JSON payload SHA-256 `26f59330dd930b44062b2e86fc5967421f9a5e29c093c787b871cd89a4d71aa2`). It contains 3,141 components; 2,954 have no `licenses` field. This includes file-level components and should not be compared directly with the SPDX package count.
- All three workflow artifacts are temporary GitHub Actions artifacts, currently scheduled to expire on **2027-03-25**. They are not a durable software release archive. Preserve the original files and build metadata in a versioned release package after the final source revision is fixed; do not substitute these older artifacts for SBOMs generated from the final commit.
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
