# REACTR: a reproducible workflow for comparative gene-family exploration, evaluated on Arabidopsis and rice

**Research article draft — evidence updated 2026-12-24; author revision required; target journal not selected**

Nathan Lee

**Keywords:** comparative genomics; gene families; Snakemake; orthology; synteny; reproducibility; Arabidopsis; rice

## Abstract

Comparative characterization of gene families requires coordinated retrieval and processing of genome assemblies, gene annotations, protein sequences, and analysis tools. REACTR is an open-source, Snakemake-based workflow that organizes these operations into a configurable, provenance-aware pipeline. It supports dataset preparation, sequence-similarity and domain searches, multiple-sequence alignment and phylogenetic inference, annotation and synteny analyses, and optional downstream analyses including promoter characterization and experimental-design utilities.

We executed the pinned two-species workflow using *Arabidopsis thaliana* as the base/reference (NCBI assembly GCF_000001735.4) and *Oryza sativa* subsp. *japonica* as the target (GCF_001433935.1). The full Snakemake run completed 2,456 of 2,456 steps. A pilot comparison against a frozen OrthoDB v11.0 subset evaluated 20 qualifying groups and 69 unique rice-side family/protein predictions. All 69 prediction accessions mapped uniquely to the checksum-verified rice proteome. The comparison yielded 37 true positives, 32 false positives, and 4 false negatives (micro precision 0.536, recall 0.902, and F1 0.673; macro F1 0.698). These figures measure concordance with a small, lexicographically selected computational reference subset, not biological ground truth. The completed CDS/NCBI consistency evaluation uniquely mapped all 90,836 reconstructed CDS predictions to matching-assembly NCBI CDS records; 90,835 (99.9989%) were exact nucleotide matches. Arabidopsis matched 48,260/48,261 predictions (99.9979%), and rice 42,575/42,575 (100%). Nine additional NCBI reference CDS records (four Arabidopsis and five rice) had no corresponding prediction mapping. The comparison retained one same-length Arabidopsis nucleotide mismatch and separately flagged 42 CDS lengths not divisible by three, 152 internal-stop records, and 348 predicted-translation/reference-protein mismatches; these categories can overlap and translation checks use the standard genetic code. Crosswalk exceptions were retained, including unresolved RNA links and one explicitly annotated trans-splicing interval.

Controlled four-core performance runs evaluated nested workloads of 1, 5, and 20 OrthoDB families with three replicates per workload; all nine replicates completed all scheduled Snakemake steps. Median timed execution was 79.0, 112.7, and 192.4 minutes, respectively, with median sampled aggregate peak RSS of 7.66, 8.33, and 8.59 GiB. These are descriptive measurements from GitHub-hosted Ubuntu runners: underlying CPU models varied between replicates, and the external-asset cache was missed by the three small-workload jobs, although setup and asset installation were outside the timed interval. The results therefore do not establish hardware-controlled or generally portable scaling.

## Introduction

Gene-family analysis commonly spans heterogeneous reference resources and command-line tools. Reproducibility depends not only on recording software versions, but also on defining assembly inputs, annotation identifiers, parameter choices, intermediate-file contracts, and provenance across workflow stages. REACTR addresses this integration problem through a modular workflow with configurable target and comparison taxa and explicit analysis outputs.

The intended contribution is an auditable computational workflow for organizing comparative gene-family exploration. The software is evaluated on three distinct axes: (i) implementation correctness under deterministic tests, (ii) concordance with independent public computational references, and (iii) empirical resource requirements on representative workloads. These axes are not interchangeable: passing software tests does not establish biological correctness, and agreement with a reference resource is not proof of biological truth.

## Workflow design and implementation

REACTR is implemented as a Snakemake workflow. The recommended catalog entry point is `workflow/Snakefile`, which includes the compatibility root workflow. Workflow configuration is maintained under `config/`; rule-specific Conda environments are defined under `workflow/envs/`. The repository also provides OCI and Apptainer build recipes for portable execution. The controller and analysis environments, optional dependencies, external databases, and licensed assets are documented separately; optional tools are not assumed to be present in the core environment.

The data-preparation stage retrieves configured genome, proteome, and annotation resources, processes GFF3 annotations, extracts coding sequences, prepares search databases, and creates species-scoped identifiers and synteny inputs. Download and assembly provenance are retained. The query-family stage prepares protein query sets and coordinates sequence-similarity searches, HMMER domain discovery, and query-scoped downstream analyses. Depending on configuration and available dependencies, downstream analyses include multiple-sequence alignment, phylogenetic inference, annotation and gene-structure summaries, chromosomal visualization, promoter analysis, primer design, and optional CRISPR guide discovery. The exact enabled stages are determined by the workflow rules and configuration; optional analyses must not be described as universally executed.

## Materials and methods

### Fixed study design and full workflow execution

The primary study design uses *A. thaliana* (NCBI taxonomy 3702; RefSeq assembly GCF_000001735.4, TAIR10.1) as the base/reference and *O. sativa* subsp. *japonica* (taxonomy 39947; assembly GCF_001433935.1, IRGSP-1.0) as the target. Taxon discovery is disabled and assembly accessions are explicit. The exact NCBI assembly package sizes and SHA-256 values are committed in `study/manifests/datasets.yaml` and `study/manifests/checksums.sha256`. There is a documented NCBI Datasets CLI provenance discrepancy: the full-study `run_manifest.json` reports 18.30.1, whereas the dataset specification and later archive-inspection reference-package downloader report 18.44.1; see `docs/manuscript/software_inventory.md`. The study configuration pins OrthoDB v11.0 (1), preserves isoforms, and uses 20 representative protein query families. The Snakemake workflow engine is described in (2, 3).

The full pinned workflow was executed on 2026-12-23 from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`, using four cores. The runner recorded a completed run manifest with the exact selectors, config/input checksums, software environment, commands and stage outcomes. The Snakemake log records 2,456/2,456 steps complete. The run and its environment, logs, file inventory and work directory are preserved in [GitHub Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and the corresponding [durable study archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The offline quick-validation stage also passed; this profile is a software check and not a biological validation.

### Recorded software and database versions

The original full-study `run_manifest.json` directly records Python 3.12.10, Snakemake 8.25.5, and NCBI Datasets CLI 18.30.1. The archived full-run stdout identifies HMMER 3.4 and DIAMOND 2.1.12.166 by their executable banners. Other tool versions in `docs/manuscript/software_inventory.md` are dependency or external-asset pins from the repository configuration, not independently observed versions from a complete archived Conda package export. The dataset specification lists NCBI Datasets CLI 18.44.1, and the later archive-inspection reference-package download manifest also records 18.44.1; this differs from the original full-study runtime record (18.30.1) and is retained as an unresolved provenance discrepancy. The MCScanX bounds-safety patch `dag-score-vector-bounds-v1` was added after the full study, for the controlled benchmark run, and was not part of the original run-20 software state.

The motif-analysis rules also invoke MEME Suite, but the exact executable version was not captured in the full-study environment manifest reviewed for this draft. We cite the suite paper but do not assign an exact MEME version; that version remains a release-audit item. The corresponding primary references are cited for NCBI Datasets (4), BLAST+ (5), DIAMOND (6), HMMER (7), Pfam (8), MUSCLE (9), IQ-TREE (10), MCScanX (11), FlashFry (12), MEME Suite (13), KaKs_Calculator (14), EMBOSS (15), Biopython (16), and SAMtools (17). Container/image digests and software licenses are tracked separately and must be verified for the exact release candidate.

### OrthoDB v11.0 reference selection and evaluation

The external gene-family reference was OrthoDB v11.0 (November 2022; Kuznetsov et al., 2023; DOI: 10.1093/nar/gkac996), distributed under CC BY 3.0 according to the project reference documentation. Retrieval used the versioned v11 API, not a moving `current` endpoint. The pilot taxonomic contexts were *A. thaliana* (taxid 3702) and *O. sativa* subsp. *japonica* (taxid 39947).

The OrthoDB search returned 8,559 candidate groups. Qualification was checked for 26 groups; 20 groups with complete, unique cross-species mappings were selected, and six checked groups were excluded. The selected groups were the lexicographically earliest qualifying group IDs. Thus, 8,533 candidates were not examined, and the selected set is a deterministic pilot subset, not a random or exhaustive sample. The group table, audited member-to-NCBI mapping table, representative query reference, query FASTA, API request provenance, and SHA-256 checksums are committed under `study/data/processed/` and documented in `benchmarks/reference/manifest.json`.

Actual rice-side predictions were extracted from the archived per-family target-BLASTP outputs. Multiple HSP rows for the same family/protein subject were consolidated into one family-scoped prediction; each subject accession had to match exactly one record in the checksum-verified rice proteome. All 69 unique family/protein predictions passed that accession crosswalk. OrthoDB reference-member mapping used complete, unique exact-sequence mappings; eight ambiguous mappings and one incomplete sequence were retained as exceptions rather than silently resolved. The extracted predictions, HSP detail, exact accession mappings, per-group and aggregate metrics, exclusions, exceptions, input checksums, and recalculated QC JSON are preserved in the durable [OrthoDB evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884) (archive SHA-256 `61e13f8c61e0b183b29b451c80e872c68d3d2e7b479ff8271f485e8cd0292a6e`). The successful [archive-inspection workflow run](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51470064884) records the extraction, comparison, and archive publication.

### Gene-model QC on the archived rice annotation

A corrected gene-model QC pass was run against the exact target-side GFF3 annotation and reconstructed CDS FASTA archived from full-study run #20. The checker evaluates exon geometry only between exon features sharing the same explicit GFF3 `Parent`; it does not misclassify the expected containment or overlap between gene, transcript, CDS, and exon feature types. The corrected report records 466,897 GFF3 features and four exon/intron-consistency flags, each involving exon features for a parent that span contigs or strands. The flagged transcript identifiers are `rna-OrsajCp102`, `rna-OrsajM_p01`, `rna-OrsajM_p05`, and `rna-OrsajM_p52`.

The archived target CDS FASTA contained 42,575 records. The associated reconstruction diagnostics retained four ambiguous-strand and one out-of-bounds exclusions. Among the CDS records assessed, the heuristic checks flagged seven frame-length failures, 110 records with internal stop codons, 112 records without an ATG start, and 49 records without a terminal stop. These categories are separate observations and may overlap; they are not mutually exclusive error classes. Alternative starts, partial models, pseudogenes, organellar translation codes, frameshifts, and other annotation-specific exceptions can affect these flags. They should be interpreted as QC indicators for review, not as proof that a record is biologically incorrect.

The compact, checksummed result summary is committed on `main` at `study/results/gene_model_qc/run20_gene_model_qc_summary.json` (merged in [PR #113](https://github.com/natlee-the-anteel/reactrv1.0/pull/113)). The full per-record JSON and its recorded hash are also preserved in the durable [OrthoDB evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884). The exact GFF3 input was 182,969,220 bytes (SHA-256 `c82599357cdea6fa7a7811aebbd26995af07fbc1a67d13f99b6d7560bc824d24`); the CDS FASTA was 63,048,457 bytes (SHA-256 `ddb175450aa3c6fb736e1f417d4c932083299ff6fc5ee719abfe05dcdeabbb43`). The full recalculated report is 18,933,871 bytes (SHA-256 `b86a7b395773e851e1b3e134b8a292f90ea2a48976584d7b173707602132d87d`).

### Sequence and annotation consistency checks

The repository provides a deterministic CDS reconstruction implementation, exact NCBI crosswalk builder, and comparator for nucleotide identity, CDS length/frame, translation, and transcript/gene relationships. PR #117 completed the analysis from the archived run #20 genomes and filtered GFF3 annotations, then retrieved the checksum-pinned NCBI CDS, protein, RNA, and GFF3 packages for both assemblies. The rice reconstruction was identical to the original archived workflow CDS FASTA across all 42,575 record identifiers and sequences. Crosswalks used exact versioned accessions and GFF3 Parent relationships; gene symbols, descriptions, substring matching, version stripping, fuzzy matching, and sequence similarity were not used to create aliases.

### Performance measurement

The benchmark used nested query subsets of 1, 5, and 20 families from the frozen OrthoDB v11 pilot, with three fresh-work-directory replicates per scale and four Snakemake cores per replicate. The source study inputs were staged from successful full-study run #20 before timing. All replicates used repository commit `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`, the same source study commit (`1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`), the fixed Arabidopsis-base / rice-target assemblies, and identical staged genome, annotation, and proteome files. The staged-input manifest SHA-256 was `6f5759db11a9dea9714a2f8e119fd3798a2dd799be5c92ddcec2149e1c2dc088`.

The timed interval covered full Snakemake execution only; archive retrieval, staging, Conda and external-asset setup, config generation, and dry-run were excluded. The runner recorded wall time, process-tree CPU time and aggregate RSS sampled every 200 ms, completed/scheduled Snakemake steps, post-run output and work-directory footprints, input/configuration checksums, software versions, cache state, and runner metadata. Conda cache was hit in all nine jobs. The external bioinformatics asset cache was missed in all three small replicates and hit in all six medium/large replicates; small jobs began concurrently and raced to populate the cache. Asset installation completed before the timed interval, so the cache difference does not enter the reported Snakemake wall time, but the differing cache state is retained as a comparability limitation.

All jobs used the `ubuntu-24.04` runner label, exposed four logical CPUs and approximately 16 GiB RAM, but the recorded underlying CPU models varied across replicates (AMD EPYC and Intel Xeon families). The measurements are therefore descriptive for this hosted-runner class, not a hardware-controlled scaling experiment. RSS and process-tree CPU are sampled estimates that may miss short-lived processes; disk footprints are recursive after-run measurements, not peak-disk measurements. The OrthoDB family selection is lexicographic and is not a random or exhaustive sample.

## Results

### Frozen study inputs

**Table 1.** Frozen NCBI reference assemblies used in the run-20 case study.

| Role | Species | Taxonomy ID | Assembly | Genome FASTA, bytes | Genome FASTA SHA-256 |
| --- | --- | ---: | --- | ---: | --- |
| Base/reference | *Arabidopsis thaliana* | 3702 | GCF_000001735.4 | 121,164,952 | `de99316d1d5597e9a5d40d943ff919c17d59b77116354a5d388b183b6f21075f` |
| Target | *Oryza sativa* subsp. *japonica* | 39947 | GCF_001433935.1 | 379,109,349 | `9410fd4f65d64314cc3e48fc8620172ad0713eaef9f5cdf9dcf92929407d23ff` |

The frozen input manifest includes genome, GFF3, CDS, RNA and protein package checksums; the table summarizes the assembly FASTA checksums. Full per-file checksums are in [`study/manifests/datasets.yaml`](../../study/manifests/datasets.yaml) and the [archived study-evaluation bundle](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590). A compact archive-derived copy is in [`dataset_summary.tsv`](../../study/results/publication_evidence/run20/dataset/dataset_summary.tsv).

### Software and workflow validation

The pinned two-species workflow completed successfully from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`. The Snakemake execution completed all 2,456 scheduled steps. The run manifest records the fixed Arabidopsis and rice assembly selectors, unchanged scientific parameters, configuration and biological-input checksums, environment records, and completed workflow stages. The run is archived with its logs and complete work directory in [Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [release archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). This establishes successful execution on the pinned study inputs; it does not by itself establish biological correctness.

### OrthoDB v11.0 pilot concordance

Across the 20 selected groups, the extracted rice-side predictions produced 37 true positives (TP), 32 false positives (FP), and 4 false negatives (FN). All 69 unique predicted family/protein accessions mapped exactly and uniquely to the frozen NCBI rice proteome (69/69; 100% prediction-side accession mapping coverage). The micro metrics were:

- Precision: TP/(TP+FP) = 37/69 = 0.536.
- Recall: TP/(TP+FN) = 37/41 = 0.902.
- F1: 2TP/(2TP+FP+FN) = 74/110 = 0.673.

The macro-averaged precision, recall, and F1 across groups were 0.600, 0.925, and 0.698, respectively.

**Table 2.** Aggregate agreement between REACTR rice-side predictions and frozen OrthoDB v11 rice-side membership.

| Measure | Value |
| --- | ---: |
| Frozen candidate groups | 26 |
| Qualifying groups evaluated | 20 |
| Groups excluded before evaluation | 6 |
| Distinct predicted rice accessions | 69 |
| Unique prediction-to-proteome mappings | 69/69 (100%) |
| True positives / false positives / false negatives | 37 / 32 / 4 |
| Micro precision / recall / F1 | 0.536 / 0.902 / 0.673 |
| Macro precision / recall / F1 | 0.600 / 0.925 / 0.698 |
| Reference-member mapping exceptions | 9 |

The 20 per-family TP/FP/FN, precision, recall and F1 values are retained in [`per_group_metrics.tsv`](../../study/results/publication_evidence/run20/orthology/per_group_metrics.tsv); the six excluded groups and nine unresolved reference-member mappings are separately listed in [`excluded_groups.tsv`](../../study/results/publication_evidence/run20/orthology/excluded_groups.tsv) and [`reference_exceptions.tsv`](../../study/results/publication_evidence/run20/orthology/reference_exceptions.tsv). Nine rice-side OrthoDB reference-member mapping exceptions (eight ambiguous exact-sequence matches and one incomplete sequence) were preserved and excluded from unique reference mapping. Only 26 of 8,559 candidate groups were checked in detail; the 20 selected groups were the lexicographically earliest qualifying groups, so the selection is neither random nor exhaustive. Figure 1 shows the per-family F1 distribution. The aggregate metrics and source-input checksums are in [`comparison_summary.json`](../../study/results/publication_evidence/run20/orthology/comparison_summary.json). The compact package records the source archive artifact ID and ZIP digest in [`evidence_manifest.json`](../../study/results/publication_evidence/run20/evidence_manifest.json). These results quantify agreement with the selected OrthoDB v11 computational reference subset; they are not biological ground truth, experimental function, or proof of orthology.

**Figure 1.** Rice-side F1 concordance for each of the 20 lexicographically selected OrthoDB v11 qualifying groups. Group-level scores are descriptive and are not independent biological validation.

![Figure 1. OrthoDB per-family F1](../../study/results/publication_evidence/run20/plots/orthodb_per_group_f1.svg)


### Gene-model QC diagnostics

The corrected target-side QC analysis reported four exon/intron-consistency flags among 466,897 GFF3 features. All four were exon-feature relationships whose features for one parent span contigs or strands; the checker was restricted to exon-vs-exon geometry within a shared explicit Parent. The archived target CDS FASTA contained 42,575 records. Heuristic sequence checks recorded seven frame-length failures, 110 internal-stop records, 112 records without an ATG start, and 49 without a terminal stop. CDS reconstruction retained four ambiguous-strand and one out-of-bounds exclusions. These counts describe specific QC observations and exclusions; they do not establish general annotation accuracy, and the individual sequence flags may overlap. Alternative starts, partial/pseudogene models, organellar translation codes, and other biological exceptions require separate consideration. The summary and input/report checksums are preserved in [PR #113](https://github.com/natlee-the-anteel/reactrv1.0/pull/113) and the linked archive-inspection evidence.

### Sequence and annotation checks

All 48,261 Arabidopsis predictions and all 42,575 rice predictions received unique one-to-one NCBI CDS mappings (90,836/90,836; 100% prediction-side mapping coverage). Exact nucleotide matches were 48,260/48,261 for Arabidopsis (99.9979%) and 42,575/42,575 for rice (100%); aggregate exact matches were 90,835/90,836 (99.9989%). Nine NCBI reference CDS records did not map back to a prediction (four Arabidopsis and five rice), giving 90,836/90,845 (99.9901%) reference-side coverage. No prediction records were unmapped or ambiguously mapped, and no transcript-to-gene relationship mismatches or missing gene/RNA records were recorded by the comparator.

Separate diagnostic flags included 42 CDS lengths not divisible by three (35 Arabidopsis, seven rice), 152 CDS records containing an internal stop codon (37 and 115), and 348 translated-prediction/reference-protein mismatches (70 and 278). These exception categories may overlap and are not additional nucleotide sequence mismatches. Standard-code translation does not adjudicate organellar genetic codes, RNA editing, trans-splicing, pseudogenes, partial models, or other exceptional annotations; the flags therefore identify records for review rather than proving biological error. Crosswalk exception tables preserved 275 additional identifier/annotation relationship issues: 272 unresolved RNA FASTA links (114 Arabidopsis and 158 rice), two rice transcript-to-gene Parent relationships without a unique gene parent, and one Arabidopsis explicitly annotated noncanonical trans-splicing interval (`rna-DA397_mgp34`, GFF3 line 708,794; descending `450745..234132`, strand `?`, annotated `RNA editing, trans-splicing`). That interval was retained without coordinate normalization and used only for exact ID/Parent relationships. These relationship exceptions did not reduce the CDS prediction-side one-to-one mapping coverage.

**Table 3.** Same-assembly CDS reconstruction concordance with NCBI reference CDS records.

| Species | Reconstructed CDS | NCBI reference CDS | Unique prediction mappings | Exact nucleotide matches | Exact-match rate | Unmatched reference CDS | Non-triplet lengths | Internal stops | Translation/protein mismatches | Crosswalk exceptions |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| *A. thaliana* | 48,261 | 48,265 | 48,261/48,261 | 48,260 | 99.9979% | 4 | 35 | 37 | 70 | 115 |
| *O. sativa* subsp. *japonica* | 42,575 | 42,580 | 42,575/42,575 | 42,575 | 100% | 5 | 7 | 115 | 278 | 160 |
| Aggregate | 90,836 | 90,845 | 90,836/90,836 | 90,835 | 99.9989% | 9 | 42 | 152 | 348 | 275 |

All reconstructed predictions received unique one-to-one NCBI CDS mappings. The unmatched reference records are reference-side omissions, not unmapped predictions. Crosswalk exception totals comprise 272 unresolved RNA FASTA relationships, two rice gene-parent relationships without a unique parent, and one explicitly annotated Arabidopsis noncanonical RNA-editing/trans-splicing interval. The one nucleotide mismatch, frame-length flags, internal-stop flags and translation/protein mismatches can overlap and are not mutually exclusive failure categories. The detailed summaries and crosswalk exception composition are retained in [`cds_comparison_summary.tsv`](../../study/results/publication_evidence/run20/sequence/cds_comparison_summary.tsv) and [`crosswalk_exception_summary.tsv`](../../study/results/publication_evidence/run20/sequence/crosswalk_exception_summary.tsv); full per-record outputs remain in the [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590).

The per-record comparison results, crosswalk exception tables, summaries, source-run manifest, and internal checksums are preserved in the [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590); the completed [archive-inspection workflow](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51473356590) records the checksum verification, comparisons, and publication. Same-assembly NCBI comparison is a reconstruction/annotation consistency check, not independent experimental validation or proof of biological correctness.

### Runtime and resource use
All nine predeclared benchmark replicates succeeded (three per workload), and every replicate completed every scheduled Snakemake step. The workload sets contained 1, 5, and 20 families (417, 1,486, and 9,179 query residues). Table 4 reports medians and observed min–max ranges across three replicates; sampled RSS is converted from MiB to GiB and disk sizes from bytes to decimal GB.

**Table 4.** Controlled REACTR workload execution and resource measurements (three replicates per workload).

| Workload | Families | Query residues | Replicates | Wall time, min (median; min–max) | CPU time, h (median; min–max) | Sampled peak RSS, GiB (median; min–max) | Output directory, GB (median) | Snakemake steps |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Small | 1 | 417 | 3/3 | 79.0 (67.6–79.1) | 3.51 (2.86–3.62) | 7.66 (7.42–8.56) | 0.147 | 571/571 |
| Medium | 5 | 1,486 | 3/3 | 112.7 (112.0–164.0) | 4.66 (4.65–6.42) | 8.33 (8.16–8.55) | 0.270 | 1,226/1,226 |
| Large | 20 | 9,179 | 3/3 | 192.4 (163.6–211.3) | 7.95 (7.09–9.02) | 8.59 (8.42–8.60) | 0.519 | 2,454/2,454 |

The median whole-work-directory footprints were 7.560, 7.685, and 7.938 GB for small, medium, and large workloads, respectively. These totals include approximately 7.411 GB of staged reference data; the output-directory measurements in Table 4 exclude that staged-input footprint. Detailed replicate values, host/cache records, and checksums are in [`benchmark-summary.tsv`](../../study/results/benchmarks/run-51492873066/benchmark-summary.tsv), [`benchmark-raw.csv`](../../study/results/benchmarks/run-51492873066/benchmark-raw.csv), and the [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1).

**Figure 2.** Timed Snakemake wall time by workload; points show medians and whiskers show the observed replicate min–max range.
![Figure 2. Benchmark wall time](../../study/results/benchmarks/run-51492873066/plots/wall_seconds.svg)

**Figure 3.** Sampled process-tree CPU time.
![Figure 3. Benchmark CPU time](../../study/results/benchmarks/run-51492873066/plots/cpu_hours_observed.svg)

**Figure 4.** Sampled peak aggregate resident set size.
![Figure 4. Sampled peak RSS](../../study/results/benchmarks/run-51492873066/plots/peak_aggregate_rss_mib_sampled.svg)

**Figure 5.** Post-run workflow output-directory footprint.
![Figure 5. Output footprint](../../study/results/benchmarks/run-51492873066/plots/output_bytes.svg)

**Figure 6.** Post-run whole-work-directory footprint, including staged reference inputs.
![Figure 6. Work-directory footprint](../../study/results/benchmarks/run-51492873066/plots/work_directory_bytes.svg)

**Figure 7.** Scheduled Snakemake steps in each completed replicate.
![Figure 7. Snakemake steps](../../study/results/benchmarks/run-51492873066/plots/scheduled_steps.svg)

The results show increasing observed time, workflow output size, and Snakemake step count across the nested workloads. They should not be interpreted as a portable scaling curve: host CPU models were heterogeneous, the medium and large replicate ranges were nontrivial, and asset-cache restore state differed between workload groups. All setup/cache restoration occurred before the timer, and the reported timings do not include NCBI retrieval or workflow installation.

## Discussion

The full run demonstrates that the pinned REACTR workflow can execute the defined Arabidopsis-base / rice-target pilot on real, checksum-pinned inputs. The CDS evaluation shows high same-assembly sequence concordance for the reconstructed records: 90,835 of 90,836 unique prediction-to-reference mappings were exact, with all predicted records mapped and nine reference records left unmatched. This is evidence of reconstruction consistency for these two fixed assemblies, not an independent test of biological truth. The one same-length Arabidopsis mismatch and the separate frame, stop-codon, translation, and crosswalk flags prevent describing the comparison as universally exact. The OrthoDB evaluation is a distinct computational reference comparison: its modest precision, small lexically selected sample, incomplete candidate search, and retained reference mapping exceptions limit generalization. Neither analysis should be framed as an estimate of genome-wide biological accuracy.

Several limitations constrain biological interpretation. OrthoDB membership is an independent computational reference, not experimental ground truth; the pilot is lexically selected and not representative by design. The gene-model QC counts are heuristic flags and exclusions, not a complete measure of annotation error; they do not adjudicate alternative starts, partial models, organellar codes, or all transcript-specific exceptions. Same-assembly NCBI CDS comparison checks consistency with the public annotation for the same assembly, not independent biological truth. Identifier crosswalk coverage and annotation structure affect the measurable subset. Translation checks use the standard genetic code unless exceptions are separately stratified. The offline validation profile does not exercise every external executable or production path. The completed benchmark provides empirical resource observations for the three predeclared workload sizes, but it does not establish hardware-controlled scaling: GitHub-hosted CPU models varied between replicates, and external-asset cache hits differed by workload (with all cache installation outside the timed interval). The small pilot family set is lexicographically selected, and sampled CPU/RSS plus post-run disk measurement have the limitations described above. Optional analyses depend on external tools and databases and may have separate licensing or provisioning requirements.

No wet-lab experiments are reported or implied. Predicted gene functions, homology assignments, synteny relationships, evolutionary estimates, and experimental-design candidates remain computational outputs requiring domain-specific interpretation and, where appropriate, independent experimental follow-up.

## Conclusions

REACTR provides a configurable, provenance-aware workflow for comparative gene-family analysis. The frozen Arabidopsis–rice case study demonstrates execution on real versioned inputs and supplies separate evidence for CDS reconstruction consistency, OrthoDB pilot concordance, and descriptive resource use. These evidence types have different scopes: none establishes experimental validation or general biological accuracy. The reported measurements and exceptions are preserved in machine-readable form so that the analyses can be inspected and reproduced.

## Data and software availability

The source repository is https://github.com/natlee-the-anteel/reactrv1.0. The software citation metadata lists [Zenodo DOI 10.5281/zenodo.18306541](https://doi.org/10.5281/zenodo.18306541); the repository maintainer confirms that the DOI resolver works. The exact record metadata and its correspondence to the source revision described here should be checked against the live Zenodo record when preparing the final version. The full study run is preserved at [Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [durable run archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The frozen NCBI manifest/checksum list and OrthoDB v11 pilot provenance/reference tables are committed in the repository. The corrected target-side gene-model QC summary and exact input/full-report hashes are included in [PR #113](https://github.com/natlee-the-anteel/reactrv1.0/pull/113). The complete two-species CDS per-record reports, crosswalk exceptions, aggregate summary, source manifest, and SHA256SUMS are in the [durable study-evaluation archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590); its [workflow run](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51473356590) records the successful analyses and publication. The OrthoDB pilot evaluation remains linked separately in its [durable archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884). The nine controlled benchmark records, logs, workload/configuration snapshots, environment exports, stage manifest, generated summary tables, and SVG figures are preserved in the [durable benchmark release](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1); the compact summary, raw CSV, per-record/artifact checksum manifest, and figures are committed under `study/results/benchmarks/run-51492873066/`. Compact assembly, CDS-comparison, crosswalk-exception and OrthoDB per-group evidence tables plus the per-family F1 figure are committed under `study/results/publication_evidence/run20/`. The benchmark workflow is [run #51492873066](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51492873066), on source commit `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`. An immutable container digest for the final release commit and a full third-party license audit remain outstanding. The DOI `10.5281/zenodo.18306541` resolves according to the maintainer; the DOI is included in `CITATION.cff`, but its record metadata and the exact mapping to this source revision have not been audited here. A Zenodo DOI previously listed in `CITATION.cff` could not be independently verified against a live record matching this repository and immutable source archive. Its removal from citation metadata is proposed in [PR #123](https://github.com/natlee-the-anteel/reactrv1.0/pull/123); no Zenodo DOI is claimed as a verified archive identifier in this manuscript. Add one only after the live concept and version records, exact archived commit, files, checksums and license are confirmed. No journal-specific formatting or submission requirements are claimed in this journal-neutral draft.

## Author declarations

### Author contributions
[To be completed by the author(s).]

### Funding
[State funding sources or declare that no specific funding was received.]

### Competing interests
[To be completed by the author(s).]

### Acknowledgements
[To be completed by the author(s).]

### Generative AI assistance
This working draft was prepared with assistance from ChatGPT at the maintainer's request. The author(s) must review, revise, and take responsibility for the final manuscript, and disclose AI assistance according to the selected journal's current policy.

## References

1. Kuznetsov D, et al. OrthoDB v11: annotation of orthologs in the widest sampling of species. *Nucleic Acids Research*. 2023;51(D1):D445–D451. doi:10.1093/nar/gkac996.
2. Köster J, Rahmann S. Snakemake—a scalable bioinformatics workflow engine. *Bioinformatics*. 2012;28(19):2520–2522. doi:10.1093/bioinformatics/bts480.
3. Mölder F, Jablonski KP, Letcher B, et al. Sustainable data analysis with Snakemake [version 3; peer review: 2 approved]. *F1000Research*. 2025;10:33. doi:10.12688/f1000research.29032.3.
4. O'Leary NA, Cox E, Holmes JB, et al. Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Scientific Data*. 2024;11:732. doi:10.1038/s41597-024-03571-y.
5. Camacho C, Coulouris G, Avagyan V, et al. BLAST+: architecture and applications. *BMC Bioinformatics*. 2009;10:421. doi:10.1186/1471-2105-10-421.
6. Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods*. 2021;18:366–368. doi:10.1038/s41592-021-01101-x.
7. Eddy SR. Accelerated Profile HMM Searches. *PLoS Computational Biology*. 2011;7(10):e1002195. doi:10.1371/journal.pcbi.1002195.
8. Mistry J, Chuguransky S, Williams L, et al. Pfam: The protein families database in 2021. *Nucleic Acids Research*. 2021;49(D1):D412–D419. doi:10.1093/nar/gkaa913.
9. Edgar RC. Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. *Nature Communications*. 2022;13:6968. doi:10.1038/s41467-022-34630-w.
10. Wong TKF, Ly-Trong N, Ren H, et al. IQ-TREE 3: phylogenomic inference software using complex evolutionary models. *Molecular Biology and Evolution*. 2026;43(5):msag117. doi:10.1093/molbev/msag117.
11. Wang Y, Tang H, DeBarry JD, et al. MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research*. 2012;40(7):e49. doi:10.1093/nar/gkr1293.
12. McKenna A, Shendure J. FlashFry: a fast and flexible tool for large-scale CRISPR target design. *BMC Biology*. 2018;16:74. doi:10.1186/s12915-018-0545-0.
13. Bailey TL, Boden M, Buske FA, et al. MEME SUITE: tools for motif discovery and searching. *Nucleic Acids Research*. 2009;37(Web Server issue):W202–W208. doi:10.1093/nar/gkp335.
14. Wang D, Zhang Y, Zhang Z, Zhu J, Yu J. KaKs_Calculator 2.0: a toolkit incorporating gamma-series methods and sliding window strategies. *Genomics, Proteomics & Bioinformatics*. 2010;8(1):77–80. doi:10.1016/S1672-0229(10)60008-3.
15. Rice P, Longden I, Bleasby A. EMBOSS: the European Molecular Biology Open Software Suite. *Trends in Genetics*. 2000;16(6):276–277. doi:10.1016/S0168-9525(00)02024-2.
16. Cock PJA, Antao T, Chang JT, et al. Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*. 2009;25(11):1422–1423. doi:10.1093/bioinformatics/btp163.
17. Li H, Handsaker B, Wysoker A, et al. The Sequence Alignment/Map format and SAMtools. *Bioinformatics*. 2009;25(16):2078–2079. doi:10.1093/bioinformatics/btp352.
