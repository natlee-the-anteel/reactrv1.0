# REACTR Heredity Computer Note and evidence package

The active manuscript, `manuscript.md`, is framed as a **Computer Note for *Heredity***. It describes REACTR as a software package for comparative gene-family characterization, explains its design and use, identifies inputs and outputs, and demonstrates the workflow on a pinned Arabidopsis–rice case study.

## Submission package

- [Computer Note manuscript](manuscript.md) — active venue-specific draft.
- [Standalone REACTR user manual](user_manual.md) — installation, configuration, execution, outputs, testing and troubleshooting.
- [Author information required](author_information_required.md) — author-supplied title-page, affiliation, CRediT, funding, competing-interest and acknowledgement inputs.
- [Evidence status](evidence_status.md) — supported claims, limits and exact source evidence.
- [OrthoDB discordance review](orthodb_discordance_review.md) — record-level classification of 32 outside-group protein hits and gene-level sensitivity analysis.
- [Competitor comparison](manuscript.md#positioning-relative-to-existing-gene-family-software) — feature-level comparison with PlantTribes2, PangenePro, PhytoFam and GWIscan.
- [Claim/evidence matrix](claim_evidence_matrix.csv) — claim-to-source index and wording guardrails.
- [Software/version inventory](software_inventory.md) — observed runtime versions, declared pins and unresolved provenance differences.
- [Supplementary materials](supplementary_materials.md) — study, OrthoDB, CDS and benchmark archives plus compact outputs.
- [Release checklist](release_checklist.md) — software-release and journal-submission gates.
- [Submission notes](submission_notes.md) — *Heredity* Computer Note requirements and outstanding submission steps.
- [Generated evidence inventory](generated/evidence_inventory.md) and [CSV](generated/evidence_inventory.csv) — source-linked evidence navigation and integrity records.
- [Original journal-neutral research article draft](research_article_draft_2026-12-24.md) — preserved as a historical draft; it is not the active submission manuscript.
- [Third-party notices](../../THIRD_PARTY_NOTICES.md) and [detailed license review](../optional_tools_and_licenses.md) — preliminary upstream terms and remaining component-level review.

## Evidence scope

The worked example uses frozen *Arabidopsis thaliana* base/reference assembly GCF_000001735.4 and *Oryza sativa* subsp. *japonica* target assembly GCF_001433935.1. The full workflow completed 2,456/2,456 Snakemake steps. The OrthoDB v11 comparison is a 20-group deterministic Viridiplantae-level (taxon 33090) pilot, not an unbiased accuracy assessment. A post hoc annotation/HSP review classifies all 32 outside-group protein accessions, and a gene-ID-collapsed sensitivity analysis is archived alongside the protein-level counts. The feature comparison identifies the existing tools that overlap with REACTR; no head-to-head run has yet been performed. The same-assembly CDS comparison measures reconstruction consistency, not independent biological truth. The nine-replicate benchmark reports descriptive performance on heterogeneous hosted runners.

No wet-lab or experimental functional validation is claimed. The project did not commission an independent audit or third-party reproduction. These limitations are explicit in the manuscript and evidence-status record.

## Current preparation state

The manuscript has been reframed to the Computer Note format and the software manual is included in the source tree. The last fully recorded container/SBOM build is for pre-Computer-Note commit `b2146a3f294e603ed59ca55b7d66eecb26dc31ff`; that digest does not identify the later merged Computer Note, declaration updates or PR #131 evidence revision. A fresh fast-validation run, container digest smoke test and SBOM capture are required for the final release commit.

This is an author-review draft, not a declaration that a journal submission is complete. Author approval, declarations, final reference checking, anonymous-review files, final Word/LaTeX formatting, live DOI metadata verification, and full component/data licensing review remain required.
