# Archived study-evaluation evidence package (run #20)

This compact publication-evidence package is derived from archive-inspection workflow [#51473356590](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51473356590), which inspected full-study run [#51241420309](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`.

The source artifact is GitHub Actions artifact `17723183335` (ZIP SHA-256 `73ee901c5fda3d55ed65ddc8eb4945d392f6eb42d24c470f7539b1fe1100734c`). The complete per-record reports, source inputs, extraction outputs and logs remain in the [durable study-evaluation release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590). This package is a compact copy of the verified summaries, not a substitute for that full archive.

## Contents

- `dataset/dataset_summary.tsv`: frozen base/target NCBI assembly accessions, genome FASTA byte sizes and SHA-256 values.
- `sequence/aggregate_summary.json`, `sequence/cds_comparison_summary.tsv`: exact archived aggregate same-assembly CDS mapping, exact-match and exception denominators.
- `sequence/crosswalk_exception_summary.tsv`: unresolved RNA, parent-relationship and noncanonical-trans-splicing exception counts.
- `sequence/arabidopsis_summary.json` and `sequence/rice_summary.json`: exact archived species-specific exact-match and QC metrics, including original input checksum maps.
- `sequence/arabidopsis_crosswalk_summary.json` and `sequence/rice_crosswalk_summary.json`: original exact-ID crosswalk coverage and exception breakdowns.
- `sequence/arabidopsis_reconstruction_summary.json` and `sequence/rice_reconstruction_summary.json`: original CDS reconstruction inputs, exclusions, output hashes and (for rice) identity check against archived workflow CDS.
- `checksums.json`: SHA-256 values for compact archive-derived source files.
- `orthology/comparison_summary.json`: aggregate micro/macro precision, recall, F1, exclusions and reference-mapping exceptions.
- `orthology/per_group_metrics.tsv`: exact 20-row archived family-level TP/FP/FN, precision, recall and F1.
- `orthology/excluded_groups.tsv` and `orthology/reference_exceptions.tsv`: six excluded groups and nine unresolved reference-member mappings.
- `orthology/discordant_hit_review.tsv`: post hoc record-level annotation/alignment review of all 32 rice protein accessions outside their selected OrthoDB groups (provisional categories; not independently established orthology calls).
- `orthology/gene_level_metrics.tsv`: per-family sensitivity analysis after collapsing prediction/reference accessions to rice GFF3 gene IDs (TP=37, FP=20, FN=4; precision=0.649, recall=0.902, F1=0.755).

- `orthology/group_summary.tsv`: distribution summary for per-group F1.
- `plots/orthodb_per_group_f1.svg`: per-group F1 plot; source generator is `study/scripts/plot_publication_evidence.py`.
- `evidence_manifest.json`: archive and study-run provenance.

## Reproduce the per-group figure

From the repository root:

```bash
python study/scripts/plot_publication_evidence.py \
  --per-group-metrics study/results/publication_evidence/run20/orthology/per_group_metrics.tsv \
  --output-dir study/results/publication_evidence/run20/plots
```

The figure is derived from the archived per-group metrics table; it can be regenerated without access to the full FASTA inputs. The complete study and evaluation outputs remain in the durable release.

## Interpretation limits

The OrthoDB v11 reference set consists of 20 qualifying groups selected lexicographically from 26 frozen candidates; six checked candidates were excluded because complete unique mappings were unavailable in both species. This is computational-reference concordance, not biological ground truth. The 32 protein-accession disagreements were reviewed against archived BLAST HSPs and rice GFF3 annotations: 13 related-family/probable-paralog, 10 shared-domain/remote-homology, three extra isoform records at reference-represented loci, one apparent family member omitted because its OrthoDB reference sequence was incomplete, four unresolved partial matches, and one unresolved short hit. Collapsing accessions to gene IDs changes the counts to TP=37, FP=20, FN=4; this is a counting-unit sensitivity analysis on the same pilot, not an independent accuracy benchmark. The NCBI CDS comparison uses the same assembly versions as the reconstruction inputs and is a reconstruction-consistency check, not independent experimental validation. Frame, stop-codon, translation and crosswalk exception categories can overlap and must not be summed as mutually exclusive failures.
