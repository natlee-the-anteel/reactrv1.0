# Releases and citation

## Software citation

The [version and archive provenance ledger](release_provenance_ledger.md) records the exact GitHub version tag, workflow source commits, result release assets and checksum distinctions. The repository's `CITATION.cff` powers GitHub's **Cite this repository** interface. It lists the software DOI:

- [10.5281/zenodo.18306541](https://doi.org/10.5281/zenodo.18306541)

An older README snapshot dated 23 October referenced `10.5281/zenodo.21432121`. The current repository citation metadata lists `10.5281/zenodo.18306541`; the relationship between these identifiers has not been reconciled against live Zenodo metadata in this repository audit. The DOI resolvers were not accessible to the audit environment. Do not silently substitute one DOI for the other, and do not claim that either identifier archives the exact evaluated source revision until the live record metadata, version/concept relationship, source commit, files, checksums and license are inspected.

Repository history shows that the published GitHub `v1.0.0` release dates to 2026-01-19 and its tag points to commit `c3488876f21627c69ed835a97d08080d1099fafb`, with no attached release assets. The `CITATION.cff` file is absent at that tag and first appears in repository history on 2026-07-04; its `date-released` field nevertheless says 2026-01-19. On 2026-12-24, the CFF DOI was changed from `10.5281/zenodo.1830654` to `10.5281/zenodo.18306541`. This is a verified repository-history correction, not a verification of the live Zenodo record. The repository maintainer confirms that the DOI resolver works. This documentation therefore retains the current DOI rather than removing it. A resolving DOI is not, by itself, proof that the live record identifies a particular source commit or contains every case-study result archive. Before describing it as the immutable archive of a specific release, check the live Zenodo record metadata, version/concept relationship, source revision, files, checksums and license. Do not guess whether the identifier is a concept DOI or version DOI without inspecting the record.

The primary source repository is [natlee-the-anteel/reactrv1.0](https://github.com/natlee-the-anteel/reactrv1.0). The OrthoDB-only result archive [reactr-orthodb-evaluation-51241420309-1-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51473356590) contains the OrthoDB prediction/evaluation tables and HSP details. It is not the CDS comparison package. The two-species CDS/NCBI crosswalk and comparison outputs are in the distinct [reactr-study-evaluation-51241420309-1-workflow-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590) release, whose asset is `reactr-study-evaluation-51473356590.tar.zst.part-aa` (SHA-256 `5bc5d4fb53b379c7d1dd8b3bd97bc27870ecfcb410ffcd4b866db1cd5c5da57c`). The OrthoDB raw API responses are now permanently archived in [Release `reactr-orthodb-v11-raw-51658154662-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1); the archive workflow verified 61/61 exact payload matches. Its `.tar.zst` asset SHA-256 is `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`. Study, evaluation and benchmark outputs also have separate durable GitHub Releases; see [the supplementary materials map](manuscript/supplementary_materials.md).

## Versioned software releases

Use semantic version tags and GitHub Releases. A release candidate should pass the fast validation suite, Linux/macOS installation checks, and container build/smoke tests at the exact commit to be tagged. Record the immutable OCI image digest and source commit in the release notes. Ensure that the release contains or links to the exact code, configuration, license notices and reproducibility manifests needed to recover the reported analyses.

Do not publish a semantic release while material file, license, or provenance questions remain unresolved. If a new semantic source archive is uploaded to Zenodo, reconcile its metadata and checksums with the corresponding GitHub tag before referring to the DOI as the version-specific archive.

## Scientific publication claims

Describe software tests, successful workflow execution, same-assembly sequence consistency, OrthoDB pilot concordance and benchmark resource measurements as separate evidence types. None is wet-lab or experimental functional validation. The OrthoDB sample is a deterministic lexicographic pilot, not an exhaustive/random set. The benchmark is descriptive on heterogeneous hosted-runner hardware and is not a universal scaling law.

The maintainer has decided not to commission an independent audit. No independent audit report or independent recalculation has been produced. Do not describe the study as independently reviewed or independently validated. State this limitation transparently in any manuscript or release notes.

The research manuscript and current evidence inventory are maintained in [docs/manuscript/](manuscript/README.md).
