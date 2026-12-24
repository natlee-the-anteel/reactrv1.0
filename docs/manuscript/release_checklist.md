# Current Protocols Basic Protocol release and submission checklist

A checked item means that the named evidence or document exists. It does not imply independent or biological validation.

## Existing study evidence

- [x] Freeze and checksum the Arabidopsis base/reference assembly GCF_000001735.4 and rice target assembly GCF_001433935.1.
- [x] Complete the pinned two-species workflow (2,456/2,456 Snakemake steps).
- [x] Preserve the OrthoDB v11 raw API responses and verify all 61 payloads against the recorded hashes.
- [x] Complete the 20-group OrthoDB pilot evaluation with denominators, mapping exclusions, and per-group metrics.
- [x] Complete same-assembly CDS comparison and retain unmatched records, mismatches, and crosswalk exceptions.
- [x] Re-evaluate rice gene-model QC against the matching-assembly NCBI package and distinguish the earlier 110-record archive-specific result from the later 115-record Table 3 result.
- [x] Stratify non-triplet, internal-stop, and translation-mismatch flags by nuclear versus organellar contig accession.
- [x] Identify the single Arabidopsis mismatch as the trans-spliced chloroplast rps12 record and document its circular-rotation relationship to the NCBI reference.
- [x] Complete nine 1/5/20-family benchmark replicates and preserve their logs, workload definitions, environment data, and summary outputs.
- [x] Rewrite the article in a Current Protocols Bioinformatics Basic Protocol structure for author revision.

## Required scientific evidence before submission

- [ ] Replace the 20-family lexicographic pilot with a predeclared stratified or seeded random sample of at least 100–200 eligible OrthoDB groups across family-size strata. Publish selection code, seed, exclusions, group list, and mapping attrition.
- [ ] Add a same-sample baseline, such as raw reciprocal-best-hit BLASTP or OrthoFinder, using fixed assemblies and documented parameters.
- [ ] Classify the 32 current pilot membership discordances in the expanded evaluation where possible. Do not retroactively label them as paralogs, isoforms, or threshold effects without record-level evidence.
- [ ] Rerun the full study with the benchmark's patched MCScanX build if the intended manuscript is to describe the full study and benchmark as one common software state. Otherwise maintain separate source/build descriptions.
- [ ] Rerun the 1/5/20 benchmark on a single pinned machine or runner image with uniform, documented warm-cache state.
- [ ] Record per-rule elapsed times and resource use, and separate common preparation/indexing from family-specific analysis. Report replication and variability.
- [ ] Reassess the benchmark after the software-state and sampling changes; do not claim the current small-run timing breakdown is complete.

## Required provenance and software release checks

- [x] Identify NCBI Datasets CLI 18.30.1 as the full-study workflow download executable; distinguish it from the 18.44.1 freeze-package acquisition (2026-12-21) and later reference retrieval.
- [x] Compare accessible full-run SHA-256 values against the 18.44.1 freeze manifest for the Arabidopsis genome FASTA, rice genome FASTA, and rice protein FASTA; all three match byte-for-byte.
- [ ] Inspect full-run per-species `download_provenance.json` contents and compare remaining original package asset hashes against the freeze manifest, or rerun the full study using one pinned CLI and checksum-enforced inputs.
- [x] Document the existence and scope of the historical full-study controller Conda export and explicit package list.
- [ ] Execute a new full study with the updated archive step and confirm every resolved Snakemake rule environment has readable and explicit package exports.
- [ ] Confirm the resolved MEME executable version from the new rule environment and archive its version output.
- [ ] Verify all version declarations in the article against the final run's observed environment exports.
- [ ] Build and smoke-test OCI and Apptainer images for the exact release commit; record immutable image digest(s).
- [ ] Inspect the live Zenodo record: determine concept/version DOI type and verify metadata, source revision, archive inventory, checksums, and license.
- [ ] Complete a component-level license/attribution audit for all enabled tools, databases, external assets, and redistributed files; include required notices.
- [ ] Tag the semantic software release only after the source revision, image digests, archives, DOI mapping, license notices, and reproduction instructions agree.

## Required author and journal submission tasks

- [ ] Obtain and include the full author name(s), affiliation(s) where the work was conducted, corresponding-author address, telephone, and email.
- [ ] Complete CRediT contribution roles for each author in the submission system and manuscript as required.
- [ ] Confirm funding sources or explicitly state that no specific funding was received.
- [ ] Complete the competing-interest statement, including sponsor involvement or a no-conflict declaration.
- [ ] Add acknowledgements only for contributors who are not authors and whose contribution should be acknowledged.
- [ ] Author-review and approve every protocol step, parameter, scientific interpretation, result, and reference.
- [ ] Verify every citation against the original article or official software/database record and check that in-text author-year citations match the alphabetized APA list.
- [ ] Convert the Markdown source into the current CP_Bioinformatics Protocol Word template and verify the title page, code font (Courier New, typically 9 pt), table/figure placement, and legends.
- [ ] Add an author-confirmed Conflict of Interest Statement to the Word manuscript; current journal guidance requires one even when there is no conflict.
- [ ] Complete the Word title page with full author names, work affiliations, and corresponding-author contact details.
- [ ] Complete the journal's data-sharing, acknowledgements/funding, and CRediT submission declarations.
- [ ] Contact the Current Protocols Bioinformatics Developmental Editor or submit a proposal for editorial vetting before treating the unsolicited manuscript as invited/eligible.
- [ ] Revise the AI-assistance disclosure after author review and ensure it accurately describes the tool, purpose, effect on the manuscript, and human verification.

## Interpretation guardrails

- Successful Snakemake execution demonstrates completion of the configured workflow on the specified inputs; it does not establish biological correctness.
- Same-assembly NCBI CDS agreement measures reconstruction consistency, not independent experimental validation.
- OrthoDB v11 is a computational reference, not biological ground truth. The existing lexicographic subset is a pilot only.
- Benchmark values are descriptive observations on heterogeneous hosted runners, not a hardware-controlled or universal scaling law.
- The full study and controlled benchmark used different MCScanX build states.
- The historical full-study export locks the controller environment, not every Snakemake rule environment.
- The repository has no independent audit or third-party reproduction report; do not imply one exists.
- No wet-lab or experimental functional validation is claimed.
