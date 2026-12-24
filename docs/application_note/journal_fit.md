# Journal fit assessment (checked 2026-12-24)

## Recommendation to consider: Bioinformatics — Application Note

The best initial candidate to evaluate is **Bioinformatics**, article type **Application Note**, with a likely primary category of **Genome analysis** or **Sequence analysis**. This is a candidate recommendation, not a final venue selection; author approval is still needed.

Official sources:
- [Bioinformatics author guidelines](https://academic.oup.com/bioinformatics/pages/author-guidelines)
- [Bioinformatics journal scope](https://academic.oup.com/bioinformatics/pages/about)

The journal's current author guidelines describe Application Notes as short descriptions of novel software or new algorithm implementations, databases and network services. Its format is up to four pages (approximately 2,600 words, or 2,000 words plus one figure). Software must be freely available to non-commercial users, the article must clearly state Availability and Implementation, and software must remain available for at least two years after publication. Online-only supplementary data are allowed and should be cited in the abstract. The name of the application should be included in the title. The software should be straightforward to install and broadly usable across machines.

### Fit and risk for REACTR

REACTR is a named, open-source, Snakemake-based comparative gene-family workflow that runs a real two-species case study with checksum-pinned reference data, installation/environment checks, preserved provenance and a controlled performance dataset. This maps reasonably well to an Application Note.

However, submission readiness is not established. Remaining conditions include:
- A verified, immutable archive of the exact submission version and test data with a stable DOI or equivalent archival URL. The current Zenodo identifier has not been verified; its removal from `CITATION.cff` is proposed in PR #123.
- A final public release and a documented commitment that the software will remain available for the required two-year period.
- A final container/software distribution and a concise, easy installation path.
- A shorter journal-format article: the current working draft has four tables and seven figures. The Application Note limit suggests one primary figure; most detail should move to online supplementary material. Check the final formatted page/word count against the current template.
- A selected corresponding-author contact and author-approved title.
- Completed independent audit (#92), tool/database attribution and license checks, and final reproducibility review.

### Important OUP/ISCB AI-use policy

The current Bioinformatics author guidelines state that LLMs may assist with acceptable tasks such as proofreading, translation, coding and documentation, but that it is not acceptable to use an LLM to draft a paper from a prompt. Any acceptable use that helped produce paper text, figures or other content must be explicitly declared and documented; AI use must also be disclosed in the cover letter and in Methods or Acknowledgements.

Accordingly, **the current assistant-edited manuscript text is a working scaffold, not submission-ready author prose**. The human authors must rewrite and verify the manuscript in their own scholarly voice, check every reference and scientific statement against primary evidence, and follow the journal's current AI-use disclosure requirements. Do not submit the current assistant-generated prose as if it were written independently by the authors.

### Alternative: Bioinformatics Advances

[Bioinformatics Advances author guidelines](https://academic.oup.com/bioinformaticsadvances/pages/author-guidelines) confirm that the journal publishes Application Notes and includes software, comparative genomics, sequence analysis and phylogenetics within scope. However, its guidelines state that new methods/resources must be compared with appropriate state-of-the-art alternatives using real biological data; they encourage standard or publicly available benchmark datasets where possible. REACTR currently has a controlled scaling benchmark and a single two-species demonstration, but no head-to-head comparison against alternative workflows. That is a material gap, so Bioinformatics Advances is a less safe immediate target unless the authors add a defensible comparative evaluation or establish a clearly distinct practical advance.

### Decision still required

No target journal is marked as selected in the claim/evidence matrix. Please confirm the venue before journal-specific restructuring. Until then, keep the manuscript journal-neutral and preserve all raw evidence in supplementary-ready files.
