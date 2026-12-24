# Research article and software release checklist

Use this checklist for the final software release and later journal submission. A checked item indicates that evidence currently exists or that the stated project decision has been recorded; it does not imply independent or biological validation.

## Completed study evidence

- [x] Freeze and checksum the two NCBI assemblies and required files (Arabidopsis base GCF_000001735.4; rice target GCF_001433935.1).
- [x] Complete the pinned two-species study run (#51241420309; 2,456/2,456 Snakemake steps).
- [x] Freeze the OrthoDB v11 pilot subset and preserve member-to-NCBI mappings, exclusions and provenance.
- [x] Complete the OrthoDB pilot concordance evaluation with denominators and mapping exceptions.
- [x] Complete CDS reconstruction, exact NCBI crosswalk and same-assembly comparison for both species; retain all mismatches and exceptions.
- [x] Complete corrected target-side gene-model QC; describe heuristic flags as diagnostics only.
- [x] Complete nine controlled 1/5/20-family benchmark replicates (3 per workload; 4 cores); preserve raw records, logs, environment/cache metadata and generated summaries/plots in release `reactr-benchmarks-51492873066-1`.
- [x] Update the application note, evidence matrix and benchmark methodology with observed results and the host/cache/sampling caveats.
- [x] Add a compact evidence package for assembly checksums, CDS concordance/crosswalk exceptions, OrthoDB per-group metrics/exclusions/reference exceptions, plus a reproducible per-group figure generator.
- [x] Add explicit claim verdicts (SUPPORTED, PARTIALLY SUPPORTED, NOT EVALUATED) to the claim/evidence matrix.

## Remaining before public software release and journal submission

- [x] Record the maintainer's decision not to commission an independent review (Issue #92 closed as not planned). No independent audit was performed or report produced; do not describe the study as independently audited.
- [ ] Build and smoke-test OCI/Apptainer images on the final release commit and record immutable image digest(s). A passing PR container smoke test is not itself a recorded release digest.
- [x] Retain DOI `10.5281/zenodo.18306541` in `CITATION.cff` and link the resolving DOI in documentation (maintainer confirms resolver works); PR #123 is superseded and should not be merged.
- [ ] Inspect the live Zenodo metadata and archive contents, identify whether the DOI is concept or version-specific, and check its source revision, files, checksums and license before claiming it archives this exact release.
- [ ] Select a target research-article venue and verify its current scope, article type, author instructions, figure/table limits and reference style.
- [x] Add primary citations for the major recorded software/database components to the manuscript.
- [ ] Resolve the NCBI Datasets CLI provenance discrepancy: original full-study `run_manifest.json` reports 18.30.1, while the dataset specification and later archive-inspection reference downloader report 18.44.1.
- [ ] Recover or explicitly qualify the exact MEME Suite executable version (invoked by motif rules but not captured in the archived run environment).
- [ ] Complete license/attribution review for the exact enabled tools and data.
- [ ] Rebuild the evidence inventory from the archived raw files and perform a final claim/table/figure traceability review at one immutable commit.
- [ ] Tag and publish the semantic software release after the source revision, image digest, DOI/archive mapping, license/attribution review and reproducibility instructions are reconciled. The project is proceeding without independent review; state that limitation explicitly.

## Scientific wording guardrails

- Software tests and successful workflow completion establish the tested software behavior/execution, not biological correctness.
- Same-assembly NCBI comparison establishes reconstruction consistency for these assemblies, not independent experimental validation.
- OrthoDB results are concordance with a small lexicographic computational reference subset, not biological ground truth.
- Benchmark values are descriptive on heterogeneous GitHub-hosted runner hardware; they are not a hardware-controlled or universal scaling law.
- No wet-lab validation or experimental functional validation is claimed.
