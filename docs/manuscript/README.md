# REACTR Basic Protocol manuscript and evidence package

This folder contains a Basic Protocol draft prepared for the Bioinformatics section of *Current Protocols*. The scientific topic is within the journal's comparative bioinformatics scope, and the manuscript now follows a protocol-centered structure: introduction, resources, numbered operational steps, expected results, commentary, critical parameters, troubleshooting, and time considerations.

The draft is **not yet ready for submission**. Current Protocols emphasizes methods that have already been used to generate research findings and requires enough detail for readers with limited computational experience to reproduce the workflow. Unsolicited proposals are subject to editorial vetting. The current OrthoDB evaluation is a small lexicographic pilot without a reciprocal-best-hit or OrthoFinder baseline; the benchmark used heterogeneous hosted runners; and several release, author-declaration, and reference checks remain outstanding. See the submission notes and checklist before contacting the journal.

## Files

- [manuscript.md](manuscript.md) — Basic Protocol 1 and worked Arabidopsis–rice example.
- [evidence_status.md](evidence_status.md) — verified evidence, permitted claims, unsupported claims, and required experiments.
- [claim_evidence_matrix.csv](claim_evidence_matrix.csv) — claim-to-source index and wording constraints.
- [software_inventory.md](software_inventory.md) — observed runtime versions, declared pins, historical environment-export scope, and future capture requirements.
- [provenance.md](provenance.md) — run IDs, commit IDs, archive locations, benchmark caveats, and sequence/QC exception notes.
- [supplementary_materials.md](supplementary_materials.md) — data/archive navigation and checksums.
- [author_information_required.md](author_information_required.md) — affiliation/contact, CRediT roles, funding, conflict-of-interest, acknowledgements, and author-approval inputs.
- [release_checklist.md](release_checklist.md) — scientific, software-release, author, and submission gates.
- [submission_notes.md](submission_notes.md) — Current Protocols Bioinformatics protocol-format guidance and editorial-vetting considerations.
- [generated/](generated/) — evidence inventory, normalized benchmark records, and source-manifest pointers.

## Evidence scope

The case study uses frozen *Arabidopsis thaliana* base/reference assembly GCF_000001735.4 and *Oryza sativa* subsp. *japonica* target assembly GCF_001433935.1. The full workflow completed 2,456/2,456 Snakemake steps. The OrthoDB v11 comparison is a 20-group deterministic pilot, not an unbiased accuracy assessment. The same-assembly CDS comparison measures reconstruction consistency, not independent biological truth. The nine-replicate benchmark reports descriptive performance on heterogeneous hosted runners.

No wet-lab or experimental functional validation is claimed. There is no independent audit or third-party reproduction report. The Zenodo DOI, immutable final image digest, and full third-party license/attribution audit remain to be verified.

## References and author responsibility

The manuscript uses author–year citations and an alphabetized APA-style reference list. The author must verify all references against the original publications and confirm every number, interpretation, and protocol step before submission. ChatGPT assistance is disclosed in the manuscript; the author remains responsible for final verification and revision.
