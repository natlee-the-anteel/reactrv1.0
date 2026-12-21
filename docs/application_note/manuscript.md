# REACTR: a reproducible workflow for comparative gene-family exploration

**Application note draft — not submission-ready**

Nathan Lee

## Abstract

Comparative characterization of gene families requires coordinated retrieval and processing of genome assemblies, gene annotations, protein sequences, and analysis tools. REACTR is an open-source, Snakemake-based workflow that organizes these operations into a configurable, provenance-aware pipeline. It supports dataset preparation, sequence similarity and domain searches, multiple-sequence alignment and phylogenetic inference, annotation and synteny analyses, and optional downstream analyses including promoter characterization and experimental-design utilities. The workflow includes offline software-validation fixtures, independent sequence/annotation comparison utilities, and a benchmark runner designed to capture runtime and resource use. The current repository documents OrthoDB v11.0 as a candidate reference resource and two plant assembly contexts, but the exact reference export has not yet been frozen and the small, medium, and large benchmark workloads remain blocked. Accordingly, this draft reports the software architecture and reproducibility design, not biological accuracy or measured scalability. Completion of checksum-pinned reference comparisons and replicated performance experiments is required before quantitative results or broad performance claims can be added.

## Introduction

Gene-family analysis commonly spans heterogeneous reference resources and command-line tools. Reproducibility depends not only on recording software versions, but also on defining assembly inputs, annotation identifiers, parameter choices, intermediate-file contracts, and provenance across workflow stages. REACTR addresses this integration problem through a modular workflow with configurable target and comparison taxa and explicit analysis outputs.

The intended contribution is an auditable computational workflow for organizing comparative gene-family exploration. The software should be evaluated on three distinct axes: (i) implementation correctness under deterministic tests, (ii) concordance with independent public reference data, and (iii) empirical resource requirements on representative workloads. These axes are not interchangeable: passing software tests does not establish biological correctness, and agreement with a reference resource is not proof of biological truth.

## Implementation

REACTR is implemented as a Snakemake workflow. The recommended catalog entry point is `workflow/Snakefile`, which includes the compatibility root workflow. Workflow configuration is maintained under `config/`; rule-specific Conda environments are defined under `workflow/envs/`. The repository also provides OCI and Apptainer build recipes for portable execution. The controller and analysis environments, optional dependencies, external databases, and licensed assets are documented separately; optional tools are not assumed to be present in the core environment.

The data-preparation stage retrieves configured genome, proteome, and annotation resources, processes GFF3 annotations, extracts coding sequences, prepares search databases, and creates species-scoped identifiers and synteny inputs. Download and assembly provenance are retained. The query-family stage prepares protein query sets and coordinates sequence-similarity searches, HMMER domain discovery, and query-scoped downstream analyses. Depending on configuration and available dependencies, downstream analyses include multiple-sequence alignment, phylogenetic inference, annotation and gene-structure summaries, chromosomal visualization, promoter analysis, primer design, and optional CRISPR guide discovery. The exact enabled stages are determined by the workflow rules and configuration; optional analyses must not be described as universally executed.

## Reproducibility and validation methods

### Software validation

The offline quick profile is run from a clean checkout with Python 3.12 and the pinned development requirements:

```bash
python -m pip install -r dev/requirements-dev.txt
python bin/validate_reactr.py --profile quick
```

The runner records per-check status and duration, tool versions, Python/platform metadata, repository commit and working-tree state, configuration checksum, and command logs. It exercises syntax and lint checks, the pytest suite, configuration validation, Snakemake rulegraph parsing, and small deterministic workflow fixtures. JSON, Markdown, and TSV reports are written for each run. This profile does not download production genomes, invoke the complete production bioinformatics stack, compare biological reference datasets, or measure large-genome performance.

### Independent reference comparisons

The initial reference resource selected for gene-family comparison is OrthoDB v11.0 (November 2022; Kuznetsov et al., 2023; DOI: 10.1093/nar/gkac996), distributed under CC BY 3.0 according to the project reference documentation. The pilot taxonomic contexts are *Arabidopsis thaliana* (NCBI taxonomy 3702; assembly GCF_000001735.4, TAIR10) and *Oryza sativa* subsp. *japonica* (taxonomy 39947; assembly GCF_001433935.1, IRGSP-1.0). These accessions define comparison contexts; they do not establish that every OrthoDB record maps unambiguously to those exact assembly releases.

The comparison utility requires explicit gene and family identifiers, exact matching by default, and optional explicit alias mappings. It retains one-to-many memberships and reports precision, recall, F1, denominators, unmatched pairs, exclusions, and the verified reference checksum. The reference export is not yet frozen or approved; no gene-family recovery metric is therefore reported in this draft.

Independent sequence checks compare predicted transcript, CDS, and protein records with checksum-pinned references and report exact matches, length or sequence mismatches, missing records, translation quality-control flags, and annotation mapping exceptions. The currently documented public Arabidopsis positive control is a short partial sequence excerpt. It validates handling of an independent sequence example, not complete gene-model reconstruction or general annotation accuracy. Complete version-matched genomic, transcript, CDS, protein, and GFF3 references are required for stronger reconstruction claims.

### Performance measurement

The benchmark runner is designed to execute manifest-defined workloads repeatedly and record wall time, sampled process-tree peak resident memory, summed process CPU time in CPU-hours, output-directory disk bytes, best-effort job count, command and logs, input hashes, configuration, commit, host, CPU, memory, operating system, Python, and Snakemake versions. At least three replicates per workload and a documented cache protocol are specified. Process-tree sampling at 200-ms intervals can miss short-lived processes; distributed workloads should additionally use scheduler accounting. Disk use is measured after completion rather than as peak transient use.

The small, medium, and large workload entries are currently blocked because the exact OrthoDB group export and corresponding inputs have not been frozen and checksum-pinned. The checked-in benchmark CSV contains a header only. Consequently, this draft reports no runtime, CPU-hour, memory, disk, job-count, or scaling values.

## Results

### Software and workflow validation

[Insert the archived validation run identifier, exact commit, environment, required-check counts, and report links after selecting the release candidate. Distinguish required checks from optional skips and warnings. Do not use a CI badge or a single pass as evidence of biological validity.]

### Reference concordance

[Insert metrics only after the OrthoDB export is frozen, licensed, checksum-verified, and approved. Report precision, recall, F1, denominators, alias policy, excluded/unmatched records, and exceptions. Include the exact reference release and SHA-256 values.]

### Sequence and annotation checks

[Insert exact-match denominators and exception counts from complete version-matched public reference inputs. Describe partial controls separately. Do not infer exon reconstruction correctness from a transcript/CDS/protein excerpt without a matched genomic assembly and annotation.]

### Runtime and resource use

[Insert per-workload replicate values and medians with variability, machine/container metadata, cache protocol, filesystem, concurrency, and raw measurement links. Do not compare different hardware or configurations as if they were controlled replicates.]

## Discussion

The current engineering provides a structured basis for reproducible comparative gene-family exploration: workflow orchestration, configuration validation, provenance capture, offline regression fixtures, independent-comparison utilities, and resource-measurement tooling. The strongest claims supported by the repository at this stage concern software architecture and the existence of these validation mechanisms.

Several limitations constrain biological interpretation. Reference-based metrics depend on the selected resource, taxonomic scope, assembly release, gene-model quality, identifier crosswalks, and matching policy. OrthoDB membership is an independent computational reference, not experimental ground truth. The public sequence control is partial and cannot validate genomic exon reconstruction. The offline test profile is intentionally small and does not exercise every external executable, database, download path, or production-scale workflow. Performance claims require the blocked workloads to be populated and measured under controlled conditions. Optional analyses depend on external tools and databases and may have separate licensing or provisioning requirements.

No wet-lab experiments are reported or implied. Predicted gene functions, homology assignments, synteny relationships, evolutionary estimates, and experimental-design candidates remain computational outputs requiring domain-specific interpretation and, where appropriate, independent experimental follow-up.

## Data and software availability

The source repository is https://github.com/natlee-the-anteel/reactrv1.0. The release-specific source commit, immutable container digest, validation reports, benchmark manifests and raw records, reference-data checksums, and archived source DOI must be added here after a publication release is created and verified. The current `CITATION.cff` contains a Zenodo DOI that has not been verified against a matching live record; it must not be cited as an established archive identifier until resolved. The target journal and its current author instructions have not yet been selected.

## References

1. Kuznetsov D, et al. OrthoDB v11: annotation of orthologs in the widest sampling of species. *Nucleic Acids Research*. 2023;51(D1):D445–D451. doi:10.1093/nar/gkac996.
2. Köster J, Rahmann S. Snakemake—a scalable bioinformatics workflow engine. *Bioinformatics*. 2012;28(19):2520–2522. doi:10.1093/bioinformatics/bts480.
3. Mölder F, et al. Sustainable data analysis with Snakemake. *F1000Research*. 2021;10:33. doi:10.12688/f1000research.29032.2.
4. Add primary citations for all software and databases actually used in the final evaluated workflow, including exact versions and licenses.
