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
unverified identifier. The live Zenodo record for the previously listed identifier could not be independently retrieved and matched to this repository and an immutable source archive. The unverified identifier has therefore been removed from `CITATION.cff` (PR #123); GitHub's citation interface now withholds a DOI rather than presenting an unverified archive claim.
Verify the concept DOI and version DOI against the live Zenodo record, inspect its version-specific files/checksums/metadata/license, and confirm the archived source corresponds to the exact release commit before adding a DOI to `CITATION.cff`.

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
