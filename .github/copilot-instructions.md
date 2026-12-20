# Copilot instructions for REACTR

## Project context

REACTR is a Snakemake-based comparative-genomics and gene-family characterization workflow. It integrates dataset acquisition and preparation, sequence homology searches, synteny, protein-domain analysis, multiple-sequence alignment, phylogenetics, annotation, conservation analysis, primer design, visualization, and optional CRISPR/localization tools.

The repository is being modernized for scientific reliability, reproducibility, external laboratory adoption, the Snakemake Workflow Catalog, HPC use, and high-throughput multi-species analysis.

## Mandatory working rules

1. **Follow the assigned issue.** Read the complete issue, its dependencies, and acceptance criteria before editing. Work only on that issue. Do not bundle unrelated cleanup or opportunistic refactoring.
2. **Use a branch and pull request.** Never commit directly to `main`. Keep each issue in a focused branch and PR. Do not merge your own PR or bypass human review.
3. **Inspect before changing.** Confirm current file paths, rule/function names, upstream/downstream dependencies, configuration keys, and relevant output formats. Do not rely on stale line numbers or assumptions from an earlier session.
4. **Tests accompany fixes.** Add or update small, deterministic pytest tests before or alongside substantive changes. Prefer synthetic FASTA/GFF3/TSV/tree fixtures. Do not require large genome downloads or network access for unit tests.
5. **Verify external-tool behavior.** Before adding or changing flags, parameters, defaults, or output parsing for MCScanX, BLAST, DIAMOND, HMMER, MUSCLE, IQ-TREE, MEME, GMAP, FlashFry, Primer3, KaKs_Calculator, or other tools, verify the behavior for the exact pinned version using installed CLI help or version-specific authoritative documentation. Record the version and evidence in the PR.
6. **Do not invent biological data.** Never generate fabricated search hits, mock alignments, dummy identifiers, or synthetic tool output in production paths. Test fixtures must be clearly isolated under tests and must never be consumed as real analysis results.
7. **Preserve scientific semantics.** Do not silently change biological thresholds, isoform-selection rules, identifier normalization, sequence reconstruction, or interpretation of outputs. Explain methodological implications and request human scientific review for changes that affect biological results.
8. **Preserve isoforms by default.** Do not irreversibly discard protein/transcript isoforms. If a downstream method requires representative isoforms, make the policy explicit and configurable, and emit a reversible audit/mapping table.
9. **Make workflow dependencies explicit.** Declare Snakemake inputs, outputs, logs, threads, resources, and environments. Avoid parse-time filesystem discovery, hidden dependencies, undeclared intermediates, and reliance on stale files from previous runs.
10. **Protect inputs and user data.** Never modify a file declared as an input. Avoid broad deletion (for example, `rm -rf` on shared output/data directories). Cleanup must be explicit, narrowly scoped, and safe to rerun.
11. **Fail transparently.** Do not silently suppress missing/invalid inputs or unavailable dependencies. Distinguish a valid no-hit result, an intentional skip, an unavailable optional tool, and a failed analysis in outputs/reports.
12. **Record provenance.** Preserve input identities, checksums where appropriate, assembly/database releases, software versions, configuration, and the workflow revision needed to interpret results.
13. **Benchmark optimization.** Do not claim a speed or memory improvement without measuring the same workload before and after. Ensure optimizations preserve output semantics with regression tests.
14. **Document public behavior.** Update README/configuration/methods documentation when user-visible behavior, parameters, inputs, outputs, or installation steps change. Do not rewrite documentation unrelated to the issue.
15. **Report truthfully.** In every PR, list files changed, behavior changed, tests actually run and their results, checks not run and why, remaining limitations, and any scientific decisions requiring review. Never claim unexecuted tests passed.

## Validation expectations

Where available, run the narrowest relevant checks first, then broader checks:

- `python -m pytest`
- `snakemake --lint`
- A safe Snakemake dry run using a documented test configuration
- The relevant offline fixture-based workflow test

If a tool or data dependency is unavailable, report the blocker; do not substitute fabricated output or claim success.

## Coordination

Issues are tracked under the REACTR 2.0 Epic. Respect issue dependencies and shared interfaces. In particular, coordinate changes to `config.yaml`, identifiers, output paths, and Snakefile entry points rather than allowing independent agents to redefine them. Scientific behavior changes require human review before merge.
