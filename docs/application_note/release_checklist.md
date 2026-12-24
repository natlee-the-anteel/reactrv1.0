# Application-note release checklist

Use this checklist for the final submission/release candidate. A checked item indicates that evidence currently exists; it does not imply biological or experimental validation.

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

## Remaining before submission

- [ ] Obtain the independent audit required by issue #92 from a reviewer who did not implement the study, evaluators, benchmark or manuscript.
- [ ] Reconcile any independent-audit discrepancy and record claim-by-claim PASS/PARTIAL/FAIL verdicts.
- [ ] Build and smoke-test OCI/Apptainer images on the final release commit and record immutable image digest(s). A passing PR container smoke test is not itself a recorded release digest.
- [ ] Merge the metadata correction in PR #123 (all CI checks passed); then verify the live Zenodo concept/version records against the exact archived source. Keep the DOI withheld unless source commit, files, checksums, metadata and license match; synchronize `CITATION.cff`, README and manuscript only after verification.
- [ ] Select an application-note venue and verify its current scope, article type, author instructions, figure/table limits and reference style.
- [x] Add primary citations for the major recorded software/database components to the manuscript.
- [ ] Resolve the NCBI Datasets CLI provenance discrepancy: original full-study `run_manifest.json` reports 18.30.1, while the dataset specification and later archive-inspection reference downloader report 18.44.1.
- [ ] Recover or explicitly qualify the exact MEME Suite executable version (invoked by motif rules but not captured in the archived run environment).
- [ ] Complete license/attribution review for the exact enabled tools and data.
- [ ] Rebuild the evidence inventory from the archived raw files and perform a final claim/table/figure traceability review at one immutable commit.
- [ ] Tag and publish the semantic software release only after the audit and release gates are resolved.

## Scientific wording guardrails

- Software tests and successful workflow completion establish the tested software behavior/execution, not biological correctness.
- Same-assembly NCBI comparison establishes reconstruction consistency for these assemblies, not independent experimental validation.
- OrthoDB results are concordance with a small lexicographic computational reference subset, not biological ground truth.
- Benchmark values are descriptive on heterogeneous GitHub-hosted runner hardware; they are not a hardware-controlled or universal scaling law.
- No wet-lab validation or experimental functional validation is claimed.
