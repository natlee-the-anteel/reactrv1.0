# Submission notes — *Heredity* Computer Note

**Target article type:** Computer Note  
**Journal:** *Heredity* (Nature Portfolio / Genetics Society)  
**Status:** manuscript draft prepared; author and release gates remain.

## Journal fit

The current *Heredity* Guide to Authors defines a Computer Note as a description of new or substantially updated software that addresses an important problem within the journal's broad genetics scope. It expects a clear statement of the software's aim, design, main functions, inputs and outputs. An empirical demonstration and/or comparison with other software may be included. The REACTR submission is therefore framed as a software note for comparative gene-family analysis, with the Arabidopsis–rice run as a worked demonstration—not as a conventional research article whose primary claim is a new evolutionary discovery.

The journal's current published specifications for Computer Notes are: an unstructured abstract of at most 250 words; a main text of at most 7,000 words, excluding abstract, tables/figures and references; no more than eight tables/figures; and no more than 100 references. The present draft has a 195-word abstract and is comfortably below the body-text limit. Its current layout contains one module/input/output table and no embedded figure; figure selection and export remain a final editorial choice. The title is below the journal's 150-character title-page limit.

Primary journal instructions:
- [Heredity — Guide to Authors](https://www.nature.com/hdy/authors-and-referees/gta)
- [Heredity — For Authors & Referees](https://www.nature.com/hdy/authors-and-referees)
- [Heredity — Journal Information and Aims & Scope](https://www.nature.com/hdy/journal-information)

The journal is within broad genetics and includes molecular evolution, phylogenetics, functional genomics and crop/livestock genetics. It explicitly has a Computer Note category for genetic-analysis software. This supports a reasonable scope fit, but does not predict editorial acceptance. No editor has pre-approved the manuscript.

## Software package expected for a Computer Note

The journal asks that the software package include source code or executables for at least one computer platform, a user's manual, and one or more test datasets. At submission, the package should be publicly accessible or supplied with the Computer Note for referee assessment.

The repository includes the source code, MIT license, [user manual](user_manual.md), and deterministic test fixtures under `.test/` and `tests/fixtures/`. The offline fixture can be run as documented in the manual. The source repository is public. Before submission, confirm that the exact submitted source revision is tagged/archived and that the reviewer-facing software package is stable and accessible. Do not substitute the current-main OCI digest for the post-merge digest of the final Computer Note revision.

## Manuscript preparation and review files

*Heredity* accepts initial submissions in a recognized double-spaced format that includes line numbers; a single combined text/figure file is acceptable for initial review. Final accepted manuscripts are then requested in the journal's specific format.

The repository source manuscript remains Markdown. Before uploading, export it to an accepted Word or LaTeX manuscript, set double line spacing, set all margins to at least 4 cm, add continuous page and line numbers, put the abstract on a separate page, and prepare figures/tables at appropriate resolution. Include the main-text word count on the title page (the current Markdown draft is approximately 1,690 words excluding the abstract, table and references; recalculate from the final Word/LaTeX file). References must be cited in the text by author surname and year, with the reference list alphabetized by first-author surname; list only cited published/accepted works, using the journal's current rule of the first six authors followed by et al. for longer author lists. Do not spend time applying final production typography before peer review.

The journal uses double-anonymized review by default. Prepare an anonymized review manuscript and inspect all associated files for identifying metadata, acknowledgements, author names, affiliations, self-identifying language and repository links. The public repository is owned by the submitting author; therefore a directly identifying software URL can compromise anonymity. Decide with the corresponding author whether to submit a non-anonymized manuscript or provide the software package to the editor/referees through an appropriate non-identifying review route. Do not remove software access required for evaluation without replacing it with a working reviewer route.

The title page must include the title (150 characters or fewer), names and affiliations of all authors, the corresponding author's email address, and main-text word count. Author and contribution information is tracked separately in [author_information_required.md](author_information_required.md).

## Author revision and required declarations

The author(s) must read and approve all prose, numerical results, software descriptions, citations and interpretations. Complete all author-supplied items in [author_information_required.md](author_information_required.md), including author order, institutional affiliations, corresponding-author details, funding, competing interests and acknowledgements. Confirm every author meets the journal's authorship criteria and has approved the submitted version.

The current *Heredity* Guide to Authors states that LLMs such as ChatGPT do not meet authorship criteria and that their use should be documented in the Methods section (or a suitable alternative if Methods is absent). The active draft should include a factual AI-use statement, reviewed and confirmed by the author before submission. Do not imply an AI tool independently validated the science. The author is responsible for checking every citation and scientific statement.

## Scientific and reproducibility boundaries

Keep these qualifications in the submitted version:

- The OrthoDB comparison is a 20-group lexicographic pilot from 26 groups inspected, not a random/exhaustive sample or an unbiased measure of orthology accuracy.
- The CDS comparison is against matching-assembly NCBI records and measures reconstruction consistency, not experimental truth.
- Gene-model QC flags are heuristic indicators and may reflect biological/annotation exceptions.
- Benchmark observations are descriptive measurements on heterogeneous GitHub-hosted runners, not hardware-controlled scaling laws.
- No wet-lab/experimental functional validation or independent audit/third-party reproduction is claimed.
- The historical NCBI Datasets CLI discrepancy and uncaptured historical MEME executable version remain disclosed in the software inventory.

## Final pre-submission gates

1. Author review of the manuscript and all references against primary sources (especially the tool citations and NCBI metadata).
2. Author-supplied title page, contributions, funding, competing-interest and acknowledgement statements.
3. Generate the anonymized Word/LaTeX review copy with double spacing, line numbers and a separate abstract page; decide how reviewers will access the public software without unintentionally disclosing author identity.
4. Confirm the software source/manual/test data are available at the submitted revision; rerun CI and publish a new immutable container digest/SBOM set after the Computer Note branch is merged.
5. Complete the full license/attribution review for optional tools, external databases and transitive components; SBOMs are inventories, not legal clearance.
6. Inspect the live Zenodo record and verify DOI type, source revision, file inventory, checksums and license before claiming that it archives the submitted source.
7. Confirm the final manuscript, repository README, software citation, DOI metadata, supplementary archive map and release notes agree.
