# Submission notes: Current Protocols in Bioinformatics

## Fit and route to editorial consideration

REACTR is a modular comparative-genomics workflow, and the Bioinformatics section is a plausible subject-area fit. The strongest framing is a **Protocol Article / Basic Protocol** teaching a reader how to install, configure, run, and audit a real comparative gene-family analysis—not a general software research article or a claim of biological accuracy.

Current Protocols says it does not publish novel primary research or unproven methods; it seeks detailed protocols that are known to work and have previously been used to generate research findings. The full REACTR workflow has been executed on the specified real Arabidopsis–rice inputs, with separate sequence, family-concordance, and performance evidence. That supports a protocol proposal in principle, but the small OrthoDB pilot, missing baseline, heterogeneous benchmark, and outstanding release checks weaken any claim about accuracy or performance. The protocol should focus on how to reproduce the workflow and interpret its limits.

Contributions are generally invited, but unsolicited manuscripts or proposals are also subject to editorial vetting. Before final submission, send a concise proposal and the current draft to the Current Protocols Bioinformatics Developmental Editor, Christopher Arnette (carnette@wiley.com), and ask whether this computational workflow is appropriate for a Basic Protocol. An editorial response is not guaranteed by the subject-area fit.

## Format used in the current Markdown draft

The draft has been organized around the Bioinformatics protocol style:

1. Informative title and author line.
2. Abstract followed by the title of each Basic Protocol.
3. Three to five keywords.
4. Introduction, ending with the protocol(s) presented.
5. Strategic Planning.
6. Basic Protocol 1, with an introduction, Necessary Resources, and sequential active-voice steps organized under subheadings.
7. Guidelines for Understanding Results.
8. Commentary: Background Information, Critical Parameters, Troubleshooting, and Time Considerations.
9. Data Availability Statement, Generative AI Disclosure, and alphabetized APA-style Literature Cited.
10. Numbered, titled troubleshooting table after the references.

The abstract currently contains 215 words, including the Basic Protocol title line. Current Protocols' general author guidelines set a 300-word abstract maximum and require protocol titles below the abstract; the current draft is below that limit. The Bioinformatics-specific contributor style guide has also used a 250-word target, which the draft meets.

The protocol section has 12 active-voice numbered steps, Necessary Resources are grouped as Hardware, Software, and Files, and the troubleshooting table is positioned after the references with a title and note. The article is still a **Markdown source draft**, not the final journal submission file.

## Required conversion to the journal submission file

Before submission, create the main text file in Word using the current **CP_Bioinformatics Protocol Template** linked from the journal's author resources. The Markdown structure is a working source; it does not replace the Word template or title page.

The current guidelines specify:

- A title page with the full names of authors, institutional affiliations where the work was conducted, and the corresponding author's mailing address, telephone number, and email.
- A main text file in Word using the Bioinformatics Protocol Template.
- The abstract (maximum 300 words in the current general guidelines), followed by each Basic Protocol title, then 3–5 keywords.
- A Conflict of Interest Statement in the manuscript, even when the statement is that no conflict exists.
- An Acknowledgements section (optional), including funding information where applicable.
- A Data Availability Statement and Literature Cited.
- Complete tables with titles and footnotes, placed at the end of the main text file.
- Figure legends beneath individual images during upload and as a complete list in the manuscript text; figures and supporting information are supplied as separate files.
- Code blocks in Courier New, typically 9 point, with file paths also in Courier New. In the final Word document, confirm that long code lines do not wrap in a way that changes commands.
- CRediT contribution roles selected for each author in the submission system.

The main Markdown file does not yet include an author-confirmed Conflict of Interest statement, affiliation/contact details, funding statement, CRediT roles, or acknowledgements. These are intentionally tracked in [author_information_required.md](author_information_required.md), rather than filled with unsupported declarations. They remain mandatory or author-specific submission tasks. Do not submit the current Markdown file as the final main document.

The current manuscript includes one complete titled troubleshooting table and no separate figures. If workflow diagrams or result figures are added, export them as separate files, add their legends beneath each image and in a complete legends list in the main text, and check permissions for any third-party material.

## Citation and data availability

- The article uses author–year citations and an alphabetized APA-style reference list. All 16 listed references are cited in the current text. The author must still verify every reference against the primary publication or official software/database record and approve all scientific interpretations.
- Include permanent data/software links in the Data Availability Statement. The GitHub evidence releases are linked in the draft. The DOI in CITATION.cff (10.5281/zenodo.18306541) has not been validated against its live Zenodo metadata, version/concept relationship, deposited files, checksums, and license; do not describe it as a verified archive until that review is complete.
- The author must confirm that the shared release files and links will remain public and that the exact source revision used for the protocol can be retrieved.

## Scientific evidence gates that affect suitability

The present pilot and benchmark are transparent, but they are not yet strong enough to carry a broad performance or accuracy claim. Before submission:

1. Expand the OrthoDB pilot to a predeclared stratified or seeded random sample of at least 100–200 eligible groups and include a baseline such as reciprocal-best-hit BLASTP or OrthoFinder.
2. Rerun the full study with the patched MCScanX build used by the benchmark, or retain the two source/build states as separate evaluations and avoid claiming a single software state.
3. Rerun the 1/5/20 benchmark on a pinned host with a uniform cache policy and per-rule elapsed time to separate common preparation from per-family compute.
4. Execute the new environment-capture workflow and inspect all per-rule Conda exports and the MEME version output.
5. Inspect the full-run NCBI download-provenance records and reconcile all remaining input hashes with the separate freeze manifest (three primary FASTA assets already match).
6. Complete the immutable image digest, Zenodo-record inspection, and component-level license/attribution audit.

If these experiments cannot be completed before initial contact, present the current limitations explicitly and ask the editor whether the documented pilot is appropriate for a proposed protocol. Do not describe the current evidence as a representative or baseline-validated performance evaluation.

## Official journal resources

- Current Protocols general author guidelines: https://currentprotocols.onlinelibrary.wiley.com/hub/authorguidelines
- Current Protocols in Bioinformatics author guidelines: https://currentprotocols.onlinelibrary.wiley.com/hub/journal/1934340x/authorguidelines/
- Current Protocols for Authors (Bioinformatics style-guide link): https://currentprotocols.onlinelibrary.wiley.com/hub/forauthors

The author should re-open these resources before submission because templates, style requirements, editorial contacts, and policy wording can change.
