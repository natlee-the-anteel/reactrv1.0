# Releases and citation

## Versioned releases
Use semantic version tags and GitHub Releases. Before tagging, run the test
suite, validate the example configuration, review the catalog rulegraph, and
ensure release notes match tested behavior. Do not describe planned features
or unmeasured performance as completed results.

The catalog displays the latest non-preview GitHub release when one exists.
Catalog inclusion is automatically discovered; this change does not verify
that this repository is listed.

## Citation metadata
The repository's `CITATION.cff` powers GitHub's citation interface. The
former README DOI badge and the current `CITATION.cff` contain different
Zenodo identifiers. The badge has been removed rather than displaying an
unverified identifier. The Zenodo records could not be independently resolved
during this review, so the DOI in `CITATION.cff` was not guessed or replaced.
Verify the concept DOI and version DOI against the live Zenodo record before
the next publication/release, then synchronize the citation metadata.

A concept DOI identifies the software project across versions; a version DOI
identifies one immutable archived release. Cite a version DOI for a specific
release and the concept DOI for the project generally. Do not label either
identifier verified until the record resolves to this repository and release.

## Publication claims
Describe validation tests and published case-study data separately. The
checked-in tests are primarily unit and offline integration checks; they do
not replace representative real-genome validation or establish general
accuracy. Report benchmarks only with raw data, environment details, and
reproducible methods.
