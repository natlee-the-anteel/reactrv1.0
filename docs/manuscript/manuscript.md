# Using REACTR for comparative gene-family characterization across plant genomes

Nathan Lee

## Abstract

Comparative gene-family studies require consistent assembly selection, annotation handling, sequence analysis, and traceable software execution. REACTR is a configurable Snakemake workflow that coordinates genome and annotation preparation, protein-similarity searches, domain analysis, evolutionary comparisons, synteny, and optional downstream analyses. This protocol describes how to install REACTR, configure base and target species with versioned NCBI assembly accessions, provide protein query families, validate a workflow plan, execute the analysis, and preserve outputs and provenance. The worked example uses *Arabidopsis thaliana* assembly GCF_000001735.4 as the base and *Oryza sativa* subsp. *japonica* assembly GCF_001433935.1 as the target. The archived full workflow completed 2,456 of 2,456 scheduled Snakemake steps. Supporting evaluations include a 20-group OrthoDB v11 pilot, a same-assembly CDS reconstruction comparison, and a nine-replicate 1/5/20-family performance benchmark. These evaluations are deliberately treated as separate evidence types: the OrthoDB subset was lexicographically selected and is not a representative random sample; same-assembly sequence concordance is not experimental validation; and benchmark measurements were collected on heterogeneous hosted runners. The protocol emphasizes explicit assembly selection, input checksums, review of annotation exceptions, and retention of resolved software environments. It is intended for computational biologists and molecular biologists with basic command-line familiarity.

**Basic Protocol 1: Running and auditing REACTR for comparative gene-family characterization**

**Keywords:** comparative genomics; gene families; Snakemake; plant genomes; reproducibility

## Introduction

Gene-family characterization combines information distributed across genome assemblies, gene annotations, predicted proteins, sequence-search databases, and specialist analysis tools. Results can be difficult to reproduce when assembly versions, transcript identifiers, isoform policies, and software environments are not recorded together. REACTR (Rapid Exploration and Characterization Tool for Research) addresses this integration problem with a modular Snakemake workflow and explicit configuration and provenance files (Köster & Rahmann, 2012; Mölder et al., 2025).

REACTR organizes genome and annotation preparation with query-family analyses. Depending on configuration and available dependencies, analyses can include BLASTP (Camacho et al., 2009) and DIAMOND (Buchfink et al., 2021) searches, HMMER domain searches (Eddy, 2011), Pfam annotation (Mistry et al., 2021), multiple-sequence alignment (Edgar, 2022), phylogenetic inference (Wong et al., 2026), synteny and collinearity analysis (Wang et al., 2012), motif analysis (Bailey et al., 2009), promoter characterization, primer design and primer searching (Rice et al., 2000), Ka/Ks calculation (Wang et al., 2010), sequence handling with Biopython (Cock et al., 2009), and optional CRISPR guide discovery (McKenna & Shendure, 2018). Genome and annotation retrieval use NCBI Datasets (O'Leary et al., 2024). Optional modules are not necessarily executed in every run. Some outputs, including CRISPR candidates generated from spliced CDS input, require additional genomic-locus validation before experimental use.

This article provides a reproducible route from installation to interpretation of a comparative gene-family workflow. Basic Protocol 1 describes environment setup, explicit assembly and query configuration, dry-run review, execution, output inspection, and provenance archiving. The worked Arabidopsis–rice study illustrates the expected evidence and the limits that must be retained when interpreting computational comparisons.

## Strategic Planning

Before starting, define the biological comparison and the direction of the workflow. The *base* species supplies the reference context for comparative analyses, while the *target* species is the organism in which query-family recovery and related analyses are performed. Confirm the exact NCBI assembly accession for each species; taxon identifiers alone can resolve to changing or ambiguous assemblies and should not replace explicit accessions in a reproducible analysis.

Prepare protein sequences for each query family in FASTA format. Use stable, unique FASTA identifiers and retain a mapping from each query identifier to its source gene, transcript, or protein accession. Decide whether to retain all protein isoforms or select a representative isoform. REACTR preserves isoforms by default; changing this policy changes the set of sequences available for downstream comparison.

Review the enabled workflow modules and their external data requirements before installation. Pfam, MCScanX, FlashFry, and other external assets may require substantial downloads, local compilation, or separate license/attribution review. The exact analysis path is determined by the checked-out repository revision, configuration, and available rule environments.

## Basic Protocol 1: Running and auditing REACTR for comparative gene-family characterization

### Introduction

This protocol uses the catalog entry point at the repository root and its configured workflow. For a study-specific reproduction of the archived Arabidopsis–rice example, use the study configuration and execution wrapper described in Step 10. The general workflow and the fixed case-study runner are distinct entry points and should not be combined in a single command.

### Necessary Resources

**Hardware.** A 64-bit Linux or macOS workstation or compute node with a compiler toolchain, internet access for initial installation and data retrieval, and sufficient storage for genome assemblies, annotations, sequence databases, and intermediate outputs. The worked study was executed on an Ubuntu 24.04 runner with four cores. This is a demonstrated configuration, not a universal minimum-resource guarantee. Memory and disk requirements depend on assembly size, enabled tools, and the number of query families.

**Software.** Git, curl, unzip, GNU make, a C/C++ compiler, and Conda/Miniforge. The repository installer provisions the REACTR controller environment and the declared Snakemake rule environments. The archived case study used Python 3.12.10 and Snakemake 8.25.5. Versions in the rule-specific environment files are configuration pins; do not assume that a pin alone proves the exact executable version used in a historical run.

**Files.** The repository configuration file (config/config.yaml), base and target assembly accessions, query protein FASTA records, and any study-specific input or reference manifests. For the worked example, the pinned assemblies are *A. thaliana* GCF_000001735.4 and *O. sativa* subsp. *japonica* GCF_001433935.1. Study-specific input checksums and the frozen OrthoDB v11 provenance are provided under study/manifests/ and study/data/processed/.

### Steps

#### Install and prepare the computing environment

**1. Obtain the source repository.** Clone the repository and change into the project directory.

~~~bash
git clone https://github.com/natlee-the-anteel/reactrv1.0.git
cd reactrv1.0
~~~

Use a tagged release or immutable commit for a publication analysis. Record the exact commit identifier with the run outputs; do not cite a moving branch name as the only source-version identifier.

**2. Install REACTR and its declared dependencies.** Run the repository installer from the project root.

~~~bash
bash setup.sh
~~~

The installer creates or updates the Conda controller environment, checks core executables, installs or verifies configured external assets, and asks Snakemake to create the declared rule environments. Allow sufficient time and disk space for package resolution, database installation, and compilation. On a managed cluster, follow the installation guide and adapt the environment and storage paths to local policy.

**3. Activate the environment.** For the default Miniforge installation, source the Conda shell hook and activate the environment.

~~~bash
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate reactr
~~~

If Conda is installed elsewhere, source that installation's shell hook. Confirm that the environment is active and that Snakemake is available before proceeding.

#### Configure inputs and verify the workflow

**4. Set the base and target assemblies.** Open `config/config.yaml` in a text editor. Set the `taxon_ids` and `assembly_accessions` entries for both organisms; the assembly accessions take precedence. For the worked Arabidopsis–rice example, the relevant entries are:

~~~yaml
taxon_ids:
  target: 39947
  base: 3702
assembly_accessions:
  target: GCF_001433935.1
  base: GCF_000001735.4
allow_taxon_discovery: false
~~~

Confirm that each accession matches the intended species, assembly name, and release on the NCBI Assembly page. Keep `allow_taxon_discovery: false` for a fixed-assembly analysis. Preserve the complete configuration file with the run; do not replace the other required sections of the repository's example configuration.

**5. Add query-family sequences.** Under the `queries` key in `config/config.yaml`, add one named multi-line FASTA entry for each query family. A schematic entry is shown below; replace the example header and placeholder sequence with complete protein records before validation.

~~~yaml
queries:
  MY_FAMILY: |
    >protein_accession_1 description
    FULL_AMINO_ACID_SEQUENCE_FOR_RECORD_1
    >protein_accession_2 description
    FULL_AMINO_ACID_SEQUENCE_FOR_RECORD_2
~~~

The query name may contain letters, numbers, periods, underscores, and hyphens. Each FASTA record must have a unique header and a complete amino-acid sequence. Keep a separate query-reference table that maps each sequence to its source gene, transcript, protein accession, and family membership. Preserve isoforms only when that is the intended analysis; the default `isoform_policy: preserve` retains all available isoforms.

**6. Review analysis parameters and optional modules.** Check the `mcscanx`, `thresholds`, `isoform_policy`, `database_versions`, and `resources` sections. In the repository's example configuration, the default BLASTP target search uses an E-value threshold of `1.0e-10`, a minimum identity of `15.0%`, and at most five retained hits per query; the base search uses E-value `1.0e-5`. HMMER sequence and domain E-value thresholds are `10.0`. MCScanX defaults are `s=5`, `g=-1`, `m=25`, and `e=1.0e-5`. These are software defaults, not universal biological thresholds. Change them only with a documented rationale and preserve the exact configuration. Enable optional modules only when their external tools, databases, and license requirements are satisfied. Treat gene-family assignment as a computational hypothesis: sequence-similarity hits and synteny support interpretation but do not establish orthology or biological function by themselves.

**7. Validate the configuration and inspect a dry run.** Run the configuration validator and ask Snakemake to construct the workflow without executing it.

~~~bash
python -c 'import yaml; from pathlib import Path; import sys; sys.path.insert(0, "bin"); from config_validation import validate_user_config; validate_user_config(yaml.safe_load(Path("config/config.yaml").read_text()))'
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 4 --dry-run
~~~

Review the planned rules, input paths, output paths, and resource requests. Resolve missing files, conflicting identifiers, or unexpected rules before executing the workflow. A successful dry run checks workflow construction; it does not establish that external tools will complete or that biological results are correct.

#### Execute, inspect, and preserve outputs

**8. Execute the workflow.** When the dry run matches the intended analysis, execute the same workflow without the dry-run option.

~~~bash
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 4
~~~

Use a clean output directory for each independent analysis. Record the start and end times, host, cores, source commit, configuration checksum, and any external database versions. Do not change assembly selectors or biological parameters during a run without creating a new, separately documented analysis.

**9. Inspect the principal outputs and exceptions.** From the repository root, inspect the `data/genome/{base,target}/` and `data/proteome/{base,target}/` directories for the downloaded assemblies, annotations, proteins, and provenance records. Query-specific results are written under `output/{query}/`; run summaries and provenance records are written under `reports/` when report generation is enabled. Review the output status files and rule logs for failed, skipped, and no-hit states; these are not interchangeable. Confirm that predicted gene and transcript identifiers map to the intended source records. Retain ambiguous or missing crosswalks as exceptions rather than resolving them through fuzzy identifier matching. A workflow step completing successfully means that the configured computation completed, not that every query returned a biological hit.

**10. Reproduce the archived Arabidopsis–rice case study (optional worked example).** To run the fixed study configuration rather than the general root configuration, activate the same REACTR environment and invoke the study runner from the repository root.

~~~bash
python study/scripts/execute_full_study.py --cores 4
~~~

This runner validates the study configuration and its committed manifest checksums, then creates a fresh work directory in which the Snakemake download rule retrieves the two assemblies using the controller's NCBI Datasets CLI. The archived run manifest records CLI 18.30.1. The full archive's file inventory records per-species `download_provenance.json` files, although their contents were not exposed in the archive-inspection subset examined here. SHA-256 spot checks of accessible full-run files exactly matched the 18.44.1 freeze manifest for the Arabidopsis genome FASTA, rice genome FASTA, and rice protein FASTA. The separate freeze manifest under `study/manifests/` was generated earlier using CLI 18.44.1; these three matches do not establish byte identity for every NCBI package component. The example uses *A. thaliana* GCF_000001735.4 as base/reference and *O. sativa* subsp. *japonica* GCF_001433935.1 as target. Do not edit the study manifests or replace the frozen inputs when reproducing the published example; create a new manifest and analysis record for a different assembly or query set.

**11. Archive the complete run record.** Preserve the run manifest, full logs, input and output checksums, configuration, software environment exports, host information, and workflow outputs. The controller Conda environment should be exported in both readable and explicit package-list forms. Each Snakemake rule environment should also be captured separately; the historical full-study archive contains a controller export but not a complete set of rule-environment lockfiles. The updated workflow archive step records per-rule environments and MEME version information for future runs. Retain the original archive unchanged after publication.

**12. Prepare a reproducibility bundle for sharing.** Include a README with the repository commit, assembly accessions, database versions, command line, configuration checksum, expected output layout, limitations, and citation. Provide permanent release URLs and SHA-256 digests for downloadable archives. Do not claim that a DOI archives a particular source revision or file inventory until its live metadata and deposited objects have been inspected.

### Guidelines for Understanding Results

A completed Snakemake DAG indicates that the configured rules executed successfully on the chosen inputs. It does not show that gene-family predictions are biologically correct. Assess different validation types separately:

* **Workflow execution:** report scheduled and completed steps, exit status, logs, and exact source revision.
* **Sequence reconstruction:** compare reconstructed CDS records with matching-assembly reference records, preserve unmatched records, and report exact sequence concordance separately from frame, stop-codon, translation, and crosswalk flags.
* **Family concordance:** compare predictions against a versioned external reference, specify sampling and mapping rules, and distinguish computational group-membership disagreement from experimentally verified error.
* **Performance:** report workload composition, replicate count, cores, host model, cache state, timer boundaries, and resource-sampling method.

For the fixed Arabidopsis–rice example, the full workflow completed 2,456/2,456 scheduled steps. The OrthoDB v11 reference (Kuznetsov et al., 2023) pilot evaluated 20 qualifying groups selected lexicographically after 26 of 8,559 candidates had been checked; six checked groups were excluded for incomplete or non-unique mappings and 8,533 candidates were not examined. The pilot produced 37 true-positive, 32 additional-prediction, and 4 false-negative membership calls (micro precision 0.536, recall 0.902, F1 0.673; macro F1 0.698). The 32 additional calls occurred across 15 of the 20 groups. They were defined as predicted accessions absent from the corresponding frozen OrthoDB group. They have not been classified as paralogs, isoforms, or database-granularity mismatches, and should not be described as confirmed biological false positives.

The CDS comparison uniquely mapped 90,836 reconstructed predictions to matching-assembly NCBI CDS records; 90,835 were exact nucleotide matches (99.9989%). The one same-length Arabidopsis exception is chloroplast *rps12* protein NP_051037.1 on NC_000932.1. Its 372-nt reconstructed sequence is a circular rotation of the NCBI record, consistent with the trans-spliced multi-part GFF3 model and the order of its joined segments. It is therefore a model-order/join-boundary exception, not evidence of a single nucleotide substitution.

The 42 non-triplet CDS lengths, 152 internal-stop flags, and 348 translation mismatches are diagnostic flags, not mutually exclusive counts of confirmed errors. When records are separated by assembly contig accession, 38 non-triplet records, 147 internal-stop records, and 285 translation-mismatch records are nuclear; 4, 5, and 63 records, respectively, are organellar. The QC translation check uses the standard genetic code and does not model organellar translation tables, RNA editing, or trans-splicing. Organellar flags must therefore be interpreted separately and reviewed against the source annotation. In the rice QC, 110 internal-stop records belong to an earlier archive-specific inspection; Table 3's 115 records come from the later matching-assembly NCBI package re-evaluation. These values describe different input packages and should not be compared as if they came from one identical file set.

The controlled benchmark completed three replicates for each of 1-, 5-, and 20-family workloads. Median timed workflow durations were 79.0, 112.7, and 192.4 min, with median sampled peak RSS of 7.66, 8.33, and 8.59 GiB. The timer covered the full downstream Snakemake workflow after raw assembly, annotation, and proteome inputs had been staged. It did not include external asset installation or staging, but did include downstream indexing and shared preparation. The small workload therefore is not a measurement of query-only compute. The available logs report individual tool timings for selected operations but do not provide a complete, additive per-rule setup-versus-family-compute breakdown. These benchmark observations are descriptive only: the hosted CPU models varied, and external-asset cache state differed between small and larger jobs.

## Commentary

### Background Information

REACTR was developed to consolidate common comparative-genomics stages into one configurable workflow. Snakemake expresses dependencies and execution order, while Conda environments separate tool dependencies. The workflow's modularity allows a user to enable only the analyses required by a project, but optional tools and data resources introduce extra installation, licensing, and interpretation requirements.

The worked example is a fixed-assembly demonstration, not a benchmark of biological truth. OrthoDB membership is an independently curated computational reference, but this evaluation used a small deterministic subset and only a narrow comparison. The CDS comparison uses the same assembly releases used for reconstruction and measures internal consistency against the corresponding NCBI annotation. Neither procedure replaces an independent annotation set, experimental validation, or expert review.

### Critical Parameters

**Assembly selection.** Assembly accession is a major determinant of sequence and annotation identity. Record the accession and assembly name, not only species name or taxon ID. Use the same assembly release for all files in a comparison.

**Identifier and isoform policy.** Define how gene, transcript, and protein identifiers are related. REACTR preserves isoforms by default. Comparisons against databases that represent genes, transcripts, or orthogroups differently can change apparent family membership.

**Search thresholds.** Report the exact BLASTP e-value, identity, coverage, and maximum-hit settings. Relaxed search settings can increase recall and additional matches; do not present hits outside an external reference group as biological false positives without a follow-up classification.

**External reference sampling.** Predefine an adequate, reproducible sampling design. The current 20-family OrthoDB pilot was selected lexicographically and is useful only as an exploratory pilot. A publication-grade assessment requires a stratified or seeded random sample across family-size strata and a baseline such as reciprocal-best-hit BLASTP or OrthoFinder.

**Genetic code and organellar models.** Nuclear and organellar transcripts should not be pooled blindly for translation QC. Record translation-table selection, RNA-editing annotations, trans-splicing exceptions, and contig accessions. A standard-code stop or translation mismatch is a review flag, not an automatic exclusion.

**Software provenance.** Preserve the controller environment and each rule-specific Conda environment. The full-study workflow downloaded its assemblies with the controller-installed NCBI Datasets CLI 18.30.1. The separately generated 2026-12-21 freeze-package manifest and later archive-inspection reference retrieval used CLI 18.44.1. The two acquisitions are distinct; the full-run download hashes have not yet been compared with the freeze-manifest hashes. MEME Suite 5.5.9 was specified in the annotation environment, but the historical executable version was not recorded. The full study also predates the MCScanX bounds-safety patch used by the later benchmark. These stages must remain distinguishable.

**Performance interpretation.** Benchmark results depend on CPU, memory, cache state, workload, and which preparation steps are inside the timer. Avoid using the present hosted-runner measurements as a normalized scaling estimate.

### Troubleshooting

Use Table 1 to diagnose common installation, configuration, and interpretation problems. Inspect the earliest failed rule in the Snakemake log; downstream missing files are often consequences of that first failure. Do not interpret a failed or skipped rule as a biological no-hit result.

### Time Considerations

Installation time depends on whether Conda environments and large external assets are already available. Initial environment creation, Pfam download/indexing, and MCScanX compilation can be substantial and are not included in the controlled workflow benchmark. Analysis time depends on assembly size, enabled modules, query-family size, and resource allocation. The archived 1-, 5-, and 20-family benchmark medians are 79.0, 112.7, and 192.4 min, respectively, under the specific hosted-runner conditions described above. Users should conduct a pilot on their own infrastructure and record preparation, rule, and overall wall times separately.

## Data Availability Statement

REACTR source code, configuration, workflow definitions, and compact evidence files are available in the public repository: https://github.com/natlee-the-anteel/reactrv1.0. The full study archive is available at https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1. The OrthoDB raw-response archive is available at https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1. The OrthoDB evaluation archive is available at https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884. The CDS evaluation archive is available at https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590. The benchmark archive is available at https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1. SHA-256 values and the source-to-artifact mapping are documented in the repository's supplementary provenance files.

The repository's CITATION.cff lists DOI 10.5281/zenodo.18306541. The DOI's current record metadata and its relationship to the exact source revision and GitHub evidence archives have not yet been verified; it is not presented here as the verified archive for these outputs.

## Generative AI Disclosure

OpenAI ChatGPT (GPT-6; OpenAI) was used during manuscript preparation to organize and edit prose, inspect repository files and archived study evidence, and assist with drafting methods and interpretation text. Its use informed the presentation of several evidence qualifications, including the separation of run-stage software versions, organellar QC categories, and benchmark limitations; it did not generate or alter the underlying sequence data or computational study outputs. The author remains responsible for the submitted content. During preparation, bibliographic metadata for all 16 listed references was checked against available publisher, PubMed, or official indexing records. Numerical and provenance statements were reconciled against archived workflow logs, run manifests, and committed summary files. This is an editorial evidence cross-check, not independent scientific validation; the remaining open checks documented in the provenance and release checklist remain unresolved. The author must still review and approve every citation, technical claim, and interpretation before submission.

## Literature Cited

Bailey, T. L., Boden, M., Buske, F. A., Frith, M., Grant, C. E., Clementi, L., Ren, J., Li, W. W., & Noble, W. S. (2009). MEME SUITE: Tools for motif discovery and searching. *Nucleic Acids Research, 37*(Web Server issue), W202–W208. https://doi.org/10.1093/nar/gkp335

Buchfink, B., Reuter, K., & Drost, H.-G. (2021). Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nature Methods, 18*, 366–368. https://doi.org/10.1038/s41592-021-01101-x

Camacho, C., Coulouris, G., Avagyan, V., Ma, N., Papadopoulos, J., Bealer, K., & Madden, T. L. (2009). BLAST+: Architecture and applications. *BMC Bioinformatics, 10*, 421. https://doi.org/10.1186/1471-2105-10-421

Cock, P. J. A., Antao, T., Chang, J. T., Chapman, B. A., Cox, C. J., Dalke, A., Friedberg, I., Hamelryck, T., Kauff, F., Wilczynski, B., & de Hoon, M. J. L. (2009). Biopython: Freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics, 25*(11), 1422–1423. https://doi.org/10.1093/bioinformatics/btp163

Edgar, R. C. (2022). MUSCLE5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. *Nature Communications, 13*, 6968. https://doi.org/10.1038/s41467-022-34630-w

Eddy, S. R. (2011). Accelerated profile HMM searches. *PLoS Computational Biology, 7*(10), e1002195. https://doi.org/10.1371/journal.pcbi.1002195

Köster, J., & Rahmann, S. (2012). Snakemake—A scalable bioinformatics workflow engine. *Bioinformatics, 28*(19), 2520–2522. https://doi.org/10.1093/bioinformatics/bts480

Kuznetsov, D., Tegenfeldt, F., Manni, M., Seppey, M., Berkeley, M., Kriventseva, E. V., & Zdobnov, E. M. (2023). OrthoDB v11: Annotation of orthologs in the widest sampling of organismal diversity. *Nucleic Acids Research, 51*(D1), D445–D451. https://doi.org/10.1093/nar/gkac998

McKenna, A., & Shendure, J. (2018). FlashFry: A fast and flexible tool for large-scale CRISPR target design. *BMC Biology, 16*, 74. https://doi.org/10.1186/s12915-018-0545-0

Mistry, J., Chuguransky, S., Williams, L., Qureshi, M., Salazar, G. A., Sonnhammer, E. L. L., Tosatto, S. C. E., Paladin, L., Raj, S., Richardson, L. J., Finn, R. D., & Bateman, A. (2021). Pfam: The protein families database in 2021. *Nucleic Acids Research, 49*(D1), D412–D419. https://doi.org/10.1093/nar/gkaa913

Mölder, F., Jablonski, K. P., Letcher, B., Hall, M. B., van Dyken, P. C., Tomkins-Tinch, C. H., Sochat, V., Forster, J., Vieira, F. G., Meesters, C., Lee, S., Twardziok, S. O., Kanitz, A., VanCampen, J., Malladi, V., Wilm, A., Holtgrewe, M., Rahmann, S., Nahnsen, S., & Köster, J. (2025). Sustainable data analysis with Snakemake [version 3; peer review: 2 approved]. *F1000Research, 10*, 33. https://doi.org/10.12688/f1000research.29032.3

O'Leary, N. A., Cox, E., Holmes, J. B., Anderson, W. R., Falk, R., Hem, V., Tsuchiya, M. T. N., Schuler, G. D., Zhang, X., Torcivia, J., Ketter, A., Breen, L., Cothran, J., Bajwa, H., Tinne, J., Meric, P. A., Hlavina, W., & Schneider, V. A. (2024). Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. *Scientific Data, 11*, 732. https://doi.org/10.1038/s41597-024-03571-y

Rice, P., Longden, I., & Bleasby, A. (2000). EMBOSS: The European Molecular Biology Open Software Suite. *Trends in Genetics, 16*(6), 276–277. https://doi.org/10.1016/S0168-9525(00)02024-2

Wang, D., Zhang, Y., Zhang, Z., Zhu, J., & Yu, J. (2010). KaKs_Calculator 2.0: A toolkit incorporating gamma-series methods and sliding window strategies. *Genomics, Proteomics & Bioinformatics, 8*(1), 77–80. https://doi.org/10.1016/S1672-0229(10)60008-3

Wang, Y., Tang, H., DeBarry, J. D., Tan, X., Li, J., Wang, X., Lee, T.-h., Jin, H., Marler, B., Guo, H., Kissinger, J. C., & Paterson, A. H. (2012). MCScanX: A toolkit for detection and evolutionary analysis of gene synteny and collinearity. *Nucleic Acids Research, 40*(7), e49. https://doi.org/10.1093/nar/gkr1293

Wong, T. K. F., Ly-Trong, N., Ren, H., Demotte, P., Baños, H., Roger, A. J., Susko, E., Bielow, C., De Maio, N., Goldman, N., Hahn, M. W., Dos Reis, M., Vinh, L. S., Huttley, G., Lanfear, R., & Minh, B. Q. (2026). IQ-TREE 3: Phylogenomic inference software using complex evolutionary models. *Molecular Biology and Evolution, 43*(5), msag117. https://doi.org/10.1093/molbev/msag117

## Table 1. Troubleshooting common REACTR workflow problems

| Problem | Possible cause | Recommended action |
| --- | --- | --- |
| Configuration validation fails | Missing or ambiguous assembly accession, malformed query FASTA, or unsupported parameter combination | Recheck configuration against the schema and verify every FASTA identifier is unique. |
| Dry run reports missing inputs | Incorrect relative path, incomplete download, or output/input path mismatch | Run from the repository root, inspect the configured file paths, and verify input checksums. |
| A rule environment fails to solve | Channel conflict, platform-specific package availability, or changed package metadata | Preserve the solver output, check the environment YAML at the selected commit, and retry in a clean environment without modifying biological parameters. |
| Workflow exits with a missing output | A prior rule failed, an optional executable/database is absent, or a downstream file contract is unmet | Inspect the first failed rule and its stderr log; do not treat the missing output as a no-hit result. |
| Crosswalk is incomplete or ambiguous | Annotation versions, identifier versions, multi-parent features, or unresolved RNA/protein links | Keep an exception table and review source GFF3 relationships. Avoid gene-symbol or substring-based fuzzy matching. |
| Internal stops or translation mismatches appear | Partial models, organellar genetic codes, RNA editing, trans-splicing, pseudogenes, or annotation conventions | Stratify by contig accession and annotation exceptions; inspect records individually before changing the model. |
| Benchmark time is unusually high | Shared assembly preparation, database indexing, memory pressure, host variation, or cache miss | Record the runner and cache state; use per-rule timing and a fixed host before comparing workloads. |

*Note.* QC flags, failed workflow rules, and no-hit results represent different states. Review the relevant provenance and log records before interpreting an empty output.
