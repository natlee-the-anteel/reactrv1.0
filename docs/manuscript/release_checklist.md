# Heredity Computer Note and software-release checklist

A checked item means the stated evidence or operation exists for the named source revision. It does not imply independent biological validation, legal clearance, author approval, or journal acceptance.

## Completed scientific and software evidence

- [x] Freeze and checksum the Arabidopsis base/reference assembly (GCF_000001735.4) and rice target assembly (GCF_001433935.1).
- [x] Complete the pinned two-species study run (#51241420309; 2,456/2,456 Snakemake steps).
- [x] Freeze and evaluate the OrthoDB v11 pilot, retaining the 20/26 inspected-group denominator, exclusions, mappings and exceptions.
- [x] Complete CDS reconstruction and exact NCBI crosswalk/comparison for both species, retaining mismatch and crosswalk exceptions.
- [x] Complete corrected target-side gene-model QC; describe flags as heuristic diagnostics.
- [x] Complete nine controlled 1/5/20-family benchmark replicates (three per workload; four cores); preserve raw records, logs, environment/cache metadata, summaries and plots.
- [x] Verify all 61 frozen OrthoDB raw API payloads against the provenance manifest and publish the permanent checksummed release `reactr-orthodb-v11-raw-51658154662-1` (archive SHA-256 `1cf7635a889aef11d6e890183a958921fbf7032267d6a8f1424082e78abc17cd`).
- [x] Reconcile manuscript quantitative claims against the committed OrthoDB, CDS and benchmark source summaries and the generated source-linked evidence inventory.
- [x] Add a feature-level novelty comparison covering PlantTribes2, PangenePro, PhytoFam and GWIscan; avoid claiming first or best gene-family pipeline.
- [x] Review the 32 OrthoDB-discordant protein accessions against archived BLAST HSPs and rice annotations; add accession- and gene-level summaries with explicit provisional categories.
- [x] Report both prediction-to-reference and reference-to-prediction CDS denominators, including the nine unmatched NCBI reference records.
- [x] Preserve the prior journal-neutral research-article draft separately; reframe the active manuscript as a Computer Note.
- [x] Add a standalone user manual and maintain deterministic test data/fixtures in the public source repository.
- [x] Record the maintainer's decision not to commission an independent audit. No independent audit/report exists; this remains an explicit limitation.

## Previous verified container build (historical pre-Computer-Note revision)

**Source commit:** `b2146a3f294e603ed59ca55b7d66eecb26dc31ff`

- [x] Fast validation succeeded on this exact main commit: [workflow run #51665357631](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51665357631).
- [x] Container build and digest smoke test succeeded on this exact main commit: [workflow run #51665357617](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51665357617).
- [x] Immutable Linux/amd64 OCI image recorded: `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:1f614ca9ae9d7f4b1c127d11985ed7144b87103a1101c6374a8b84a82d7fb6d6`.
- [x] Digest-manifest artifact captured (Actions artifact 17801332292; ZIP SHA-256 `1be57f234f42f91b7d552c9b5bb3d15501751229a884749458532e423a064d1b`).
- [x] SPDX SBOM captured (artifact 17800519820; ZIP SHA-256 `26b3fcdfd142d4a4ab81520323d6a656aff1d8158250c3213407e9eeb030e52b`; 283 package records).
- [x] CycloneDX SBOM captured (artifact 17800503292; ZIP SHA-256 `825c3cf81958247cc19e480d29be06f7f6481c96e07a3d4f5b72779daef0a934`; 3,141 components).

**Revision boundary:** the digest and SBOMs above identify the earlier pre-Computer-Note main commit only. They are historical evidence and must not be cited as evidence for the current release.

## Verified post-PR #131 container build

**Source commit:** `713dcd6d5b19afcba165cce6740f6b1554201630`

- [x] Fast validation passed: [workflow run #51840633814](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633814).
- [x] Container build and immutable digest smoke test passed: [workflow run #51840633775](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51840633775).
- [x] Immutable Linux/amd64 image: `ghcr.io/natlee-the-anteel/reactrv1.0@sha256:135852e1e8d3d5752e19fdd7633bc92f6d817464a978780abf0f844c44b5c04f`.
- [x] Digest manifest Actions artifact #17870276887; ZIP SHA-256 `12bace08e1f45e1d2ce4e64e219abc213d0e20b69542b816e2292b0269ae2acb`.
- [x] SPDX artifact #17869852737; ZIP SHA-256 `b661b92b8e0949abcecdc0bc8624a5f5fe80af3d864f376b14684de457458fce`; 283 package records, 273 `licenseConcluded: NOASSERTION`.
- [x] CycloneDX artifact #17868954904; ZIP SHA-256 `8dbf56e512368a5a6b1225fadd543988c2ae844403b3ee130792352ca8b81050`; 3,141 components.
- [ ] Preserve the digest manifest and SBOM artifacts in a durable release/archive before Actions artifact retention expires (2027-03-25).
- [ ] Repeat build and SBOM generation after the remaining biological case-study and provenance documentation PRs are merged, then bind that final digest to the new semantic software release.

**Important revision boundary:** this successful build is for the PR #131 merge commit only. It is not the image for subsequent PR #133 or #134, and it is not yet a final semantic software release. SBOMs are inventories, not license clearance.

## Verified version and archive inventory

- [x] Inspect current GitHub tags/releases: the published semantic version is `v1.0.0` (tag commit `c3488876f21627c69ed835a97d08080d1099fafb`, 2026-01-19); it has no manually attached assets and predates `CITATION.cff`. The current source has moved to main commit `713dcd6d5b19afcba165cce6740f6b1554201630` after PR #131.
- [x] Create a release provenance ledger that separates workflow source revisions, full-study/evaluation/benchmark data releases, OCI images and semantic software tags.
- [x] Reconcile the benchmark release asset checksum: the Release asset SHA-256 is `d5d38e37c8b3304cecae1dde22eecb1407a51048a6aa778534ede7444c1ccd4a`; `fb7f46...` is the large-replicate-3 Actions artifact ZIP checksum, not the combined Release asset checksum.
- [x] Point the supplementary-materials map at the later OrthoDB evaluation release attempt `51473356590`, preserving the earlier attempts as historical archives.

## Remaining before public software release

- [ ] Complete component-level license and attribution review for the actual enabled tools, optional tools, external databases/assets, and resolved/transitive dependencies. The SPDX inventory records `licenseConcluded: NOASSERTION` for 273/283 package records; SBOM generation is not license clearance.
- [ ] Reconcile both DOI identifiers seen in repository history (`10.5281/zenodo.18306541` in current `CITATION.cff`; `10.5281/zenodo.21432121` in an older README snapshot). Inspect live Zenodo record metadata, DOI type (concept/version), archived source revision, files, checksums and license. Do not assume either ID is the correct version DOI until verified.
- [ ] Generate the final revision's immutable OCI digest and fresh SBOMs after the final manuscript/evidence changes merge.
- [ ] Reconcile the final Git commit, DOI/Zenodo record, release archive, image digest, license notices and citation metadata.
- [ ] Choose the next semantic version (the existing `v1.0.0` tag must not be moved or overwritten) and publish a new software release only after the above items are reconciled.
- [ ] Prune confirmed stale branches after merge and CI review. Do not delete historical study/evaluation tags or releases that preserve provenance. The connected GitHub interface does not currently expose branch/tag/package deletion actions.

## Additional scientific evaluation still required

- [ ] Complete one curated, literature-backed gene-family case study through executed REACTR MSA, phylogeny, MCScanX synteny/duplication and gene-structure outputs, then compare membership and topology/context with published sources.
- [ ] Run a larger, randomly sampled OrthoDB group evaluation with a recorded seed and a separate comparator (for example OrthoFinder, or a prespecified BLASTP baseline distinct from the current target-BLASTP-only screen).
- [ ] If claiming advantage over named software, perform a head-to-head run of REACTR and available comparators on a common pinned dataset and harmonized resource limits. The current manuscript comparison is a literature/documentation feature matrix, not a performance benchmark.
- [ ] Validate promoter, primer, CRISPR and synteny outputs against suitable independent or published expectations, or narrow those module claims further.

## Remaining before journal submission

- [ ] Author revision and approval of every technical description, result, citation, interpretation and figure/table.
- [ ] Verify references against primary sources and confirm bibliographic metadata, including the corrected OrthoDB v11 DOI (10.1093/nar/gkac998).
- [ ] Complete author/title-page information and statements: author order, affiliations, corresponding-author details, contributions, funding, competing interests and acknowledgements.
- [ ] Confirm the Computer Note's current journal fit and final manuscript length/figure count; current draft abstract is 195 words and the body is below the 7,000-word limit.
- [ ] Export a submission copy to Word or LaTeX in a recognized double-spaced format with line numbers and a separate abstract page.
- [ ] Prepare files consistent with *Heredity*'s default double-anonymized peer review; resolve the conflict between anonymization and the author-identifying public software repository URL or arrange a reviewer-access route.
- [ ] Confirm the AI-use statement is accurate and retained in the Methods or a suitable alternative section as required by the current author instructions.
- [ ] Submit the source package, manual and test dataset with a stable public/reviewer-accessible release.

## Scientific wording guardrails

- Software tests and successful workflow completion establish tested execution behavior, not biological correctness.
- Same-assembly NCBI comparison establishes reconstruction consistency for the specified assemblies, not independent experimental validation.
- OrthoDB results are concordance with a small lexicographic pilot subset, not biological ground truth or an unbiased accuracy estimate.
- Benchmark values are descriptive on heterogeneous GitHub-hosted runner hardware; they are not hardware-controlled or universal scaling estimates.
- The project proceeded without an independent audit by maintainer decision; do not imply independent review or third-party reproduction.
- No wet-lab or experimental functional validation is claimed.
