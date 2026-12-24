# Submission notes: Current Protocols in Bioinformatics

## Fit and route to editorial consideration

REACTR is a modular comparative-genomics workflow, and the Bioinformatics section is a plausible subject-area fit. The strongest framing is a **Protocol Article / Basic Protocol** teaching a reader how to install, configure, run, and audit a real comparative gene-family analysis—not a general software research article or a claim of biological accuracy.

Current Protocols describes Protocol Articles as its most common article type and expects methods to be established and used previously to generate research findings. Its audience includes molecular biologists who may have limited computational experience, so a command list alone is insufficient: the manuscript needs explicit resources, carefully annotated steps, expected outputs, critical parameters, troubleshooting, and timing.

Contributions are generally invited, but unsolicited manuscript proposals are also subject to editorial vetting. Before investing in the final submission package, send a concise proposal and the current draft to the Current Protocols Bioinformatics Developmental Editor and ask whether this computational workflow is appropriate for a Basic Protocol. An editorial response is not guaranteed by the subject-area fit.

## Format used in the current draft

The draft has been organized around the Bioinformatics protocol style:

1. Informative title and author line.
2. Abstract followed by the title of each Basic Protocol; the abstract has been kept below 250 words to satisfy the stricter guidance in the Bioinformatics contributor style guide.
3. Three to five keywords.
4. Introduction, ending with the protocol(s) presented.
5. Strategic Planning.
6. Basic Protocol 1, with an introduction, Necessary Resources, and sequential active-voice steps organized under subheadings.
7. Guidelines for Understanding Results.
8. Commentary: Background Information, Critical Parameters, Troubleshooting, and Time Considerations.
9. Data Availability and alphabetized APA-style Literature Cited.

The current online general author guidelines specify an abstract maximum of 300 words; the specific Bioinformatics style guide has historically used a 250-word limit. The draft follows the stricter 250-word target. Confirm the current Bioinformatics Protocol Template and live contributor style guide with the editor before submission.

## Required format and submission items

- Prepare the final file using the current **Bioinformatics Protocol Template** linked from the journal's author resources.
- Keep command blocks and code in a monospace font in the final Word document; preserve line lengths and step numbering.
- Use 3–5 keywords consistently in the manuscript and submission form.
- Use APA references in alphabetical order and verify every citation against the primary publication or official software/database reference.
- Include a data availability statement with persistent, verified links to the source and supplementary archives.
- Complete CRediT author contribution roles. Current Protocols mandates the CRediT taxonomy.
- Include a conflict-of-interest statement, even if the confirmed statement is that no conflict exists.
- Include acknowledgements only if there are non-author contributions to acknowledge; funding sources belong in the Acknowledgements section when applicable.
- Provide the title-page affiliation and corresponding-author contact information.
- Confirm any third-party copyright or permissions for figures and other material.
- Revise the AI-assistance disclosure to reflect the actual tool use, its purpose and effect, and the author's final review.

## Scientific evidence gates that affect suitability

The present pilot and benchmark are transparent, but they are not yet strong enough to carry a broad performance or accuracy claim. Before submission:

1. Expand the OrthoDB pilot to a predeclared stratified or seeded random sample of at least 100–200 eligible groups and include a baseline such as reciprocal-best-hit BLASTP or OrthoFinder.
2. Rerun the full study with the patched MCScanX build used by the benchmark, or retain the two source/build states as separate evaluations and avoid claiming a single software state.
3. Rerun the 1/5/20 benchmark on a pinned host with a uniform cache policy and per-rule elapsed time to separate common preparation from per-family compute.
4. Execute the new environment-capture workflow and inspect all per-rule Conda exports and the MEME version output.
5. Complete the image digest, Zenodo-record inspection, and component-level license/attribution audit.

If these experiments cannot be completed before initial contact, present the current limitations explicitly and ask the editor whether the documented pilot is appropriate for a proposed protocol. Do not describe the current evidence as a representative or baseline-validated performance evaluation.

## Official journal resources

- Current Protocols general author guidelines: https://currentprotocols.onlinelibrary.wiley.com/hub/authorguidelines
- Current Protocols in Bioinformatics author guidelines: https://currentprotocols.onlinelibrary.wiley.com/hub/journal/1934340x/authorguidelines/
- Current Protocols for Authors (Bioinformatics style-guide link): https://currentprotocols.onlinelibrary.wiley.com/hub/forauthors

The author should re-open these resources before submission because templates, style requirements, editorial contacts, and policy wording can change.
