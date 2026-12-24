# Run #20 gene-model QC summary

This directory contains a compact, durable summary of the corrected gene-model QC recalculation performed by PR #113 against the exact target-side files in full-study run #20.

## Source and provenance

- Full study run: [Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309)
- Durable source archive: [reactr-study-run-51241420309-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1)
- QC recalculation: [PR #113 archive inspection](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51454425094)
- Original full recalculated report: Actions artifact `reactr-study-archive-inspection-51241420309-1` (90-day artifact retention); its SHA-256 and byte size are recorded in `run20_gene_model_qc_summary.json`.

The summary commits the derived counts and the exact input hashes without committing the full 19 MB per-record JSON or large biological inputs. The target annotation and CDS FASTA must match the recorded byte sizes and SHA-256 values for this summary to apply.

## Method and interpretation

The corrected GFF3 check compares exon geometry only between exon features sharing the same explicit `Parent`. It does not treat the expected containment/overlap of gene, mRNA, CDS, and exon feature types as exon-overlap anomalies.

The CDS checks are heuristic diagnostics of the supplied target CDS FASTA. They are not a validation of transcript completeness, splice sites, intron sequence composition, alternative translation starts, functional annotation, or experimental biology. The retained exclusions and anomalies must be reported rather than silently corrected.

See [run20_gene_model_qc_summary.json](run20_gene_model_qc_summary.json) for all counts, feature IDs, input hashes, source run metadata, and the checksum of the original full recalculated report.
