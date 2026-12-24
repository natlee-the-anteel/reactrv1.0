# Releases and citation

## Software citation

The repository's `CITATION.cff` powers GitHub's **Cite this repository** interface. It lists the software DOI:

- [10.5281/zenodo.18306541](https://doi.org/10.5281/zenodo.18306541)

The repository maintainer confirms that the DOI resolver works. This documentation therefore retains the DOI rather than removing it. A resolving DOI is not, by itself, proof that the live record identifies a particular source commit or contains every case-study result archive. Before describing it as the immutable archive of a specific release, check the live Zenodo record metadata, version/concept relationship, source revision, files, checksums and license. Do not guess whether the identifier is a concept DOI or version DOI without inspecting the record.

The primary source repository is [natlee-the-anteel/reactrv1.0](https://github.com/natlee-the-anteel/reactrv1.0). The OrthoDB raw API responses are now permanently archived in [Release `reactr-orthodb-v11-raw-51658154662-1`](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1); the archive workflow verified 61/61 exact payload matches. Its `.tar.zst` asset SHA-256 is `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`. Study, evaluation and benchmark outputs also have separate durable GitHub Releases; see [the supplementary materials map](manuscript/supplementary_materials.md).

## Versioned software releases

Use semantic version tags and GitHub Releases. A release candidate should pass the fast validation suite, Linux/macOS installation checks, and container build/smoke tests at the exact commit to be tagged. Record the immutable OCI image digest and source commit in the release notes. Ensure that the release contains or links to the exact code, configuration, license notices and reproducibility manifests needed to recover the reported analyses.

Do not publish a semantic release while material file, license, or provenance questions remain unresolved. If a new semantic source archive is uploaded to Zenodo, reconcile its metadata and checksums with the corresponding GitHub tag before referring to the DOI as the version-specific archive.

## Scientific publication claims

Describe software tests, successful workflow execution, same-assembly sequence consistency, OrthoDB pilot concordance and benchmark resource measurements as separate evidence types. None is wet-lab or experimental functional validation. The OrthoDB sample is a deterministic lexicographic pilot, not an exhaustive/random set. The benchmark is descriptive on heterogeneous hosted-runner hardware and is not a universal scaling law.

The maintainer has decided not to commission an independent audit. No independent audit report or independent recalculation has been produced. Do not describe the study as independently reviewed or independently validated. State this limitation transparently in any manuscript or release notes.

The research manuscript and current evidence inventory are maintained in [docs/manuscript/](manuscript/README.md).
