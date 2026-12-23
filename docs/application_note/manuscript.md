# REACTR: a reproducible workflow for comparative gene-family exploration

**Application note draft — evidence updated 2026-12-23; not submission-ready**

Nathan Lee

## Abstract

Comparative characterization of gene families requires coordinated retrieval and processing of genome assemblies, gene annotations, protein sequences, and analysis tools. REACTR is an open-source, Snakemake-based workflow that organizes these operations into a configurable, provenance-aware pipeline. It supports dataset preparation, sequence-similarity and domain searches, multiple-sequence alignment and phylogenetic inference, annotation and synteny analyses, and optional downstream analyses including promoter characterization and experimental-design utilities.

We executed the pinned two-species workflow using *Arabidopsis thaliana* as the base/reference (NCBI assembly GCF_000001735.4) and *Oryza sativa* subsp. *japonica* as the target (GCF_001433935.1). The full Snakemake run completed 2,456 of 2,456 steps. A pilot comparison against a frozen OrthoDB v11.0 subset evaluated 20 qualifying groups and 69 unique rice-side family/protein predictions. All 69 prediction accessions mapped uniquely to the checksum-verified rice proteome. The comparison yielded 37 true positives, 32 false positives, and 4 false negatives (micro precision 0.536, recall 0.902, and F1 0.673; macro F1 0.698). These figures measure concordance with a small, lexicographically selected computational reference subset, not biological ground truth. A complete two-species CDS/NCBI consistency evaluation and controlled performance replicates are in progress; no sequence-concordance rates or performance measurements are reported here.

## Introduction

Gene-family analysis commonly spans heterogeneous reference resources and command-line tools. Reproducibility depends not only on recording software versions, but also on defining assembly inputs, annotation identifiers, parameter choices, intermediate-file contracts, and provenance across workflow stages. REACTR addresses this integration problem through a modular workflow with configurable target and comparison taxa and explicit analysis outputs.

The intended contribution is an auditable computational workflow for organizing comparative gene-family exploration. The software is evaluated on three distinct axes: (i) implementation correctness under deterministic tests, (ii) concordance with independent public computational references, and (iii) empirical resource requirements on representative workloads. These axes are not interchangeable: passing software tests does not establish biological correctness, and agreement with a reference resource is not proof of biological truth.

## Implementation

REACTR is implemented as a Snakemake workflow. The recommended catalog entry point is `workflow/Snakefile`, which includes the compatibility root workflow. Workflow configuration is maintained under `config/`; rule-specific Conda environments are defined under `workflow/envs/`. The repository also provides OCI and Apptainer build recipes for portable execution. The controller and analysis environments, optional dependencies, external databases, and licensed assets are documented separately; optional tools are not assumed to be present in the core environment.

The data-preparation stage retrieves configured genome, proteome, and annotation resources, processes GFF3 annotations, extracts coding sequences, prepares search databases, and creates species-scoped identifiers and synteny inputs. Download and assembly provenance are retained. The query-family stage prepares protein query sets and coordinates sequence-similarity searches, HMMER domain discovery, and query-scoped downstream analyses. Depending on configuration and available dependencies, downstream analyses include multiple-sequence alignment, phylogenetic inference, annotation and gene-structure summaries, chromosomal visualization, promoter analysis, primer design, and optional CRISPR guide discovery. The exact enabled stages are determined by the workflow rules and configuration; optional analyses must not be described as universally executed.

## Reproducibility and validation methods

### Fixed study design and full workflow execution

The primary study design uses *A. thaliana* (NCBI taxonomy 3702; RefSeq assembly GCF_000001735.4, TAIR10.1) as the base/reference and *O. sativa* subsp. *japonica* (taxonomy 39947; assembly GCF_001433935.1, IRGSP-1.0) as the target. Taxon discovery is disabled and assembly accessions are explicit. The exact NCBI Datasets retrieval package, required CDS/protein/RNA/GFF3/genome file sizes and SHA-256 values, and a checksum list are committed in `study/manifests/datasets.yaml` and `study/manifests/checksums.sha256`. The study configuration pins OrthoDB v11.0, preserves isoforms, and uses 20 representative protein query families.

The full pinned workflow was executed on 2026-12-23 from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`, using four cores. The runner recorded a completed run manifest with the exact selectors, config/input checksums, software environment, commands and stage outcomes. The Snakemake log records 2,456/2,456 steps complete. The run and its environment, logs, file inventory and work directory are preserved in [GitHub Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and the corresponding [durable study archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The offline quick-validation stage also passed; this profile is a software check and not a biological validation.

### OrthoDB v11.0 reference selection and evaluation

The external gene-family reference was OrthoDB v11.0 (November 2022; Kuznetsov et al., 2023; DOI: 10.1093/nar/gkac996), distributed under CC BY 3.0 according to the project reference documentation. Retrieval used the versioned v11 API, not a moving `current` endpoint. The pilot taxonomic contexts were *A. thaliana* (taxid 3702) and *O. sativa* subsp. *japonica* (taxid 39947).

The OrthoDB search returned 8,559 candidate groups. Qualification was checked for 26 groups; 20 groups with complete, unique cross-species mappings were selected, and six checked groups were excluded. The selected groups were the lexicographically earliest qualifying group IDs. Thus, 8,533 candidates were not examined, and the selected set is a deterministic pilot subset, not a random or exhaustive sample. The group table, audited member-to-NCBI mapping table, representative query reference, query FASTA, API request provenance, and SHA-256 checksums are committed under `study/data/processed/` and documented in `benchmarks/reference/manifest.json`.

Actual rice-side predictions were extracted from the archived per-family target-BLASTP outputs. Multiple HSP rows for the same family/protein subject were consolidated into one family-scoped prediction; each subject accession had to match exactly one record in the checksum-verified rice proteome. All 69 unique family/protein predictions passed that accession crosswalk. OrthoDB reference-member mapping used complete, unique exact-sequence mappings; eight ambiguous mappings and one incomplete sequence were retained as exceptions rather than silently resolved. The full extraction and comparison reports are preserved in [the OrthoDB evaluation workflow run](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51455709009).

### Sequence and annotation consistency checks

The repository provides a deterministic CDS reconstruction implementation, exact NCBI crosswalk builder, and a comparator for sequence identity, length/frame, translation, and transcript/gene relationships. A separate archive-based evaluation is reconstructing both species from the completed run and retrieving the exact frozen NCBI CDS, protein, RNA, and GFF3 files. The rice reconstruction is required to reproduce the archived run's target CDS FASTA record-for-record before sequence comparison is accepted.

That two-species CDS/NCBI evaluation is still in progress. Consequently, this draft does not report exact-match rates, translation concordance rates, or aggregate CDS mapping coverage. Same-assembly NCBI comparison is a reconstruction/annotation consistency check, not independent experimental validation or proof of biological correctness. Exact versioned identifiers and GFF3 Parent relationships are used for crosswalks; ambiguous, missing, duplicated, and one-to-many records remain explicit exceptions. Translation checks use the standard genetic code and require separate interpretation for organellar, exceptional, partial, or non-standard translation cases.

### Performance measurement

The benchmark protocol defines nested workloads containing 1, 5, and 20 query families from the frozen OrthoDB pilot, with three replicates per scale and four cores per replicate. The base/target assembly roles and benchmark commands have been corrected to use the pinned Arabidopsis-base / rice-target study configuration. The benchmark workflow stages the same genome, annotation, and proteome inputs before timing; downloads and environment setup are outside the timed Snakemake execution interval.

The runner records wall time, sampled process-tree CPU time and aggregate peak RSS (200-ms sampling), Snakemake step counts, post-run output/work-directory disk footprints, exact input/configuration hashes, host/software metadata, cache state, and logs. Short-lived processes may be missed by 200-ms sampling; disk footprint is measured after completion, not as peak transient use. Three controlled replicates per workload have not yet been executed. The checked-in `benchmarks/benchmark-results.csv` remains header-only, and this draft reports no runtime, CPU-hour, memory, disk, job-count, or scaling values.

## Results

### Software and workflow validation

The pinned two-species workflow completed successfully from source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`. The Snakemake execution completed all 2,456 scheduled steps. The run manifest records the fixed Arabidopsis and rice assembly selectors, unchanged scientific parameters, configuration and biological-input checksums, environment records, and completed workflow stages. The run is archived with its logs and complete work directory in [Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [release archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). This establishes successful execution on the pinned study inputs; it does not by itself establish biological correctness.

### OrthoDB v11.0 pilot concordance

Across the 20 selected groups, the extracted rice-side predictions produced 37 true positives (TP), 32 false positives (FP), and 4 false negatives (FN). All 69 unique predicted family/protein accessions mapped exactly and uniquely to the frozen NCBI rice proteome (69/69; 100% prediction-side accession mapping coverage). The micro metrics were:

- Precision: TP/(TP+FP) = 37/69 = 0.536.
- Recall: TP/(TP+FN) = 37/41 = 0.902.
- F1: 2TP/(2TP+FP+FN) = 74/110 = 0.673.

The macro-averaged precision, recall, and F1 across groups were 0.600, 0.925, and 0.698, respectively. Nine rice-side OrthoDB reference-member mapping exceptions (eight ambiguous exact-sequence matches and one incomplete sequence) were preserved and excluded from unique reference mapping. The group selection and mapping rules constrain interpretation: only 26 of 8,559 candidate groups were checked in detail, the 20 selected groups were the lexicographically earliest qualifying groups, and the selection is neither random nor exhaustive. These results quantify agreement with the selected OrthoDB v11 computational reference subset; they are not biological ground truth, experimental function, or proof of orthology.

### Sequence and annotation checks

The complete two-species CDS reconstruction / NCBI comparison is pending. No exact sequence-concordance rate, prediction/reference mapping rate, translation concordance rate, or aggregate CDS result is asserted at this stage. These results will be added only after the archived rice reconstruction passes its record-for-record identity check against the original run output and the two exact NCBI reference packages pass the frozen checksums.

### Runtime and resource use

No benchmark replicates have yet been run. No measured runtime, CPU-hour, RSS, disk footprint, or scaling result is reported.

## Discussion

The full run demonstrates that the pinned REACTR workflow can execute the defined Arabidopsis-base / rice-target pilot on real, checksum-pinned inputs and that its rice-side predictions can be compared reproducibly with a selected OrthoDB v11 pilot subset. The measured OrthoDB concordance is useful as a transparent computational reference comparison, but its modest precision, small lexically selected sample, incomplete candidate search, and retained reference mapping exceptions limit generalization. The results should not be framed as an estimate of genome-wide biological accuracy.

Several limitations constrain biological interpretation. OrthoDB membership is an independent computational reference, not experimental ground truth; the pilot is lexically selected and not representative by design. Same-assembly NCBI CDS comparison checks consistency with the public annotation for the same assembly, not independent biological truth. Identifier crosswalk coverage and annotation structure affect the measurable subset. Translation checks use the standard genetic code unless exceptions are separately stratified. The offline validation profile does not exercise every external executable or production path. Performance claims require the predeclared replicated workloads and matching environment/cache protocol. Optional analyses depend on external tools and databases and may have separate licensing or provisioning requirements.

No wet-lab experiments are reported or implied. Predicted gene functions, homology assignments, synteny relationships, evolutionary estimates, and experimental-design candidates remain computational outputs requiring domain-specific interpretation and, where appropriate, independent experimental follow-up.

## Data and software availability

The source repository is https://github.com/natlee-the-anteel/reactrv1.0. The full study run is preserved at [Actions run #20](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51241420309) and [durable run archive](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The frozen NCBI manifest/checksum list and OrthoDB v11 pilot provenance/reference tables are committed in the repository. The release-specific software commit, immutable container digest, complete CDS-comparison output, benchmark raw records/figures, independently audited publication package, and verified archival DOI must be added after those deliverables are complete. The existing `CITATION.cff` contains a Zenodo DOI that has not been independently verified against a matching live record; it must not be cited as an established archive identifier until resolved. The target journal and its current author instructions have not yet been selected.

## References

1. Kuznetsov D, et al. OrthoDB v11: annotation of orthologs in the widest sampling of species. *Nucleic Acids Research*. 2023;51(D1):D445–D451. doi:10.1093/nar/gkac996.
2. Köster J, Rahmann S. Snakemake—a scalable bioinformatics workflow engine. *Bioinformatics*. 2012;28(19):2520–2522. doi:10.1093/bioinformatics/bts480.
3. Mölder F, et al. Sustainable data analysis with Snakemake. *F1000Research*. 2021;10:33. doi:10.12688/f1000research.29032.2.
4. Add primary citations for all software and databases actually used in the final evaluated workflow, including exact versions and licenses.
