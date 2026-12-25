# REACTR: a reproducible workflow for comparative gene-family characterization across plant genomes

**Article type: Computer Note**

## Abstract

Comparative gene-family analysis requires researchers to combine genome assemblies, gene annotations, protein sequences, similarity searches, domain models, phylogenetic methods and gene-level characterization tools. These steps are often performed with separate programs and manually coordinated identifiers, parameters and intermediate files. REACTR (Rapid Exploration And Characterization Tool for Research) is an open-source Snakemake workflow that integrates these operations for reproducible exploration of candidate gene families across a user-defined base and target species. Users provide NCBI Assembly accessions and one or more protein FASTA queries; the workflow retrieves and prepares reference datasets, performs sequence-similarity and domain searches, and organizes enabled downstream analyses such as alignment, phylogenetic inference, synteny, annotation, promoter analysis and primer design. Run manifests and per-assembly provenance record input checksums, workflow revision, configuration and available software metadata. We demonstrate the workflow using *Arabidopsis thaliana* and *Oryza sativa* subsp. *japonica*. The pinned run completed 2,456/2,456 scheduled workflow steps. A 20-group OrthoDB v11 pilot and same-assembly coding-sequence comparison illustrate how REACTR outputs can be checked against external references, while also showing why these checks must not be interpreted as experimental validation or a general estimate of biological accuracy. Source code, documentation and deterministic test datasets are publicly available.

**Keywords:** comparative genomics; gene families; workflow; orthology; plant genomics; reproducibility

## Background and aim

Gene-family characterization is a recurring task in molecular evolution, functional genomics and crop genetics. A typical analysis begins with one or more protein sequences and proceeds through the retrieval of genome assemblies and annotations, homolog searches, protein-domain identification, multiple-sequence alignment, phylogenetic analysis and inspection of gene structure or genomic context. Common sequence-search and profile-HMM approaches are implemented in widely used tools such as BLAST+ (Camacho et al. 2009), DIAMOND (Buchfink et al. 2021) and HMMER (Eddy 2011), while Pfam provides curated protein-family models (Mistry et al. 2021). Depending on the biological question, investigators may also examine duplication history, promoter regions, physicochemical properties, primer candidates or genome-editing targets.

Although mature programs are available for most individual steps, combining them across species requires careful management of assembly selection, sequence identifiers, file formats, parameters and intermediate results. This coordination can become difficult to reproduce when analyses are distributed across scripts and interactive sessions. REACTR was developed to provide a configurable workflow for comparative gene-family exploration, with explicit target/base species roles and machine-readable records of the inputs and execution state.

The purpose of REACTR is to organize and document a reproducible analysis path, not to replace expert assessment of orthology, gene models or biological function. Its search results identify candidates for subsequent investigation. Their interpretation depends on the quality of the input assemblies and annotations, selected thresholds, database coverage and the biological context of the gene family.

## Positioning relative to existing gene-family software

REACTR is not the first automated plant gene-family workflow, and its novelty should not be framed as a new homology-search or phylogenetic method. PlantTribes2 already supports assignment to precomputed orthologous gene-family scaffolds, multiple-sequence alignment, phylogeny, substitution-rate analysis and large-scale duplication inference (Wafula et al. 2023). PangenePro automates BLAST-based candidate identification, InterProScan domain validation and core/dispensable/unique pangenes classification across multiple genomes (Fatima et al. 2025). The 2026 PhytoFam preprint describes a Nextflow workflow connecting HMMER, InterProScan, reciprocal-best-hit annotation, MUSCLE, TrimAl and IQ-TREE3, demonstrated with the *Morus alba* MADS-box family (Parajuli et al. 2026). GWIscan is a public software pipeline combining homology search, HMMER and InterPro family signatures with optional functional characterization, alignment, motif discovery and phylogeny (GWIscan documentation; accessed 25 December 2026).

The intended distinction of REACTR is its workflow integration around explicit base/target assemblies: NCBI dataset acquisition and checksum provenance, GFF3 processing, strand/phase-aware CDS reconstruction, identifier crosswalks, reciprocal species comparisons, MCScanX-based within-species duplication and between-species collinearity, and query-scoped downstream products in one Snakemake DAG. These are workflow-engineering and data-integration contributions, not evidence that REACTR outperforms the tools below. Several downstream REACTR outputs remain conditionally enabled or not biologically evaluated; the table therefore distinguishes documented capability from evaluation evidence.

| Capability | PlantTribes2 | PangenePro | PhytoFam (2026 preprint) | GWIscan | REACTR |
| --- | --- | --- | --- | --- | --- |
| Main identification strategy | Precomputed orthogroup scaffolds | BLAST plus domain confirmation and orthologous clustering | HMMER, InterProScan confirmation and BLAST RBH annotation | Homology search, HMMER and InterPro signatures | Target BLASTP and HMMER/Pfam outputs retained as separate evidence streams |
| Multi-genome context | Comparative plant gene-family framework | Multiple genomes; core/dispensable/unique pangenes | Target proteome with reference proteins and optional outgroup | Single-proteome and multi-species modes | Explicit base/target species and NCBI assembly accessions |
| Alignment and phylogeny | Yes | Not a central documented output | MUSCLE, TrimAl and IQ-TREE3 | Alignment and phylogenetic tree options | MUSCLE and IQ-TREE rules; execution depends on configuration |
| Synteny and duplication | Large-scale duplication and Ks analyses | Pangenes clustering; not its principal synteny analysis | Not a principal workflow stage | Not listed as a core output | MCScanX within-species duplication classification and cross-species collinearity |
| Gene-model / CDS preparation | Transcript-model improvement and CDS workflows | Consumes supplied genome/proteome/annotation files | Proteome-focused input | Proteome-focused identification and annotation | NCBI genome/proteome/annotation acquisition, GFF3 processing and CDS reconstruction |
| Additional characterization | Functional annotations, Ka/Ks, duplication | Domain and pangenes classification | Domain confirmation, phylogeny | Domain architecture, physicochemical properties, signal peptide/TM/localization/GO, MEME | Annotation, promoter, primer, physicochemical, codon and CRISPR-related modules (scope is conditional) |
| Workflow and reproducibility emphasis | Modular framework and Galaxy/Bioconda access | Python/R pipeline; Linux | Nextflow with Conda/container/HPC profiles | Bioconda/source pipeline; optional external services | Snakemake DAG, assembly/input checksums, run manifests, local/Slurm profiles and tests |
| Independent biological example reported by the cited work | Multiple plant comparative examples | Multi-genome application | *M. alba* MADS-box case study | Repository documentation describes modes and outputs | Arabidopsis–rice software/evidence pilot; no curated family-through-tree-and-synteny case study yet |

The comparison is a feature-level literature/software-documentation review, not a head-to-head performance benchmark. No reproducible execution of PlantTribes2, PangenePro, PhytoFam or GWIscan on a common frozen input matrix has been completed for this manuscript. Such a comparison would require harmonized species assemblies, query/reference family definitions, database releases, resource limits and output-level scoring; runtime values reported by the respective projects are not directly comparable. The separate OrthoDB pilot below is a BLASTP-only screening evaluation, not evidence of superiority to these tools.

## Software design and implementation

REACTR is implemented in Snakemake (Köster and Rahmann 2012) and uses a directed acyclic graph to schedule data preparation and gene-family analyses. The recommended entry point is `workflow/Snakefile`; the root `Snakefile` and stage-specific entry points remain available for compatibility. Workflow configuration is provided in YAML, and rule-specific Conda environments are maintained under `workflow/envs/`. A Docker build recipe and an Apptainer definition are also provided.

The workflow has four functional layers:

1. **Reference-data preparation.** For each configured species, REACTR retrieves genome, proteome and annotation resources from NCBI Datasets (O'Leary et al. 2024), records resolved assembly metadata, processes GFF3 annotations, reconstructs coding sequences, prepares protein-search databases and creates species-scoped identifiers and synteny inputs. Explicit assembly accessions take precedence over taxonomy identifiers. Taxonomy-based assembly discovery is disabled by default and must be enabled explicitly for exploratory runs.
2. **Query-family search and filtering.** Users provide named protein FASTA query families. REACTR coordinates protein-similarity searches against the configured base and target proteomes using BLAST+ and/or DIAMOND (Camacho et al. 2009; Buchfink et al. 2021), and profile-HMM searches using HMMER (Eddy 2011) and Pfam models (Mistry et al. 2021). Query- and domain-associated outputs are retained separately so that the sequence evidence used by downstream analyses can be inspected.
3. **Gene-family characterization.** Depending on the enabled rules, available dependencies and input data, the workflow can produce multiple-sequence alignments with MUSCLE (Edgar 2022), phylogenetic trees inferred with IQ-TREE 3 (Wong et al. 2026), motif-discovery results from the MEME Suite (Bailey et al. 2015), gene annotations and structure summaries, synteny/collinearity analyses with MCScanX (Wang et al. 2012), promoter sequences and motifs, physicochemical summaries, primer candidates, codon-based comparisons and CRISPR guide candidates. These analyses are optional or conditional; their absence from a run is not evidence of a biological negative.
4. **Provenance and reporting.** Dataset-preparation rules record source accessions and checksums. The workflow can generate schema-versioned provenance manifests containing assembly and input information, file sizes and checksums, workflow revision, software/database metadata and redacted configuration fields. Logs, status markers and query-scoped output directories make it possible to distinguish completed, skipped and failed stages.

The architecture separates the data-preparation stage from query-specific analysis while retaining compatibility entry points for existing users. The main pipeline consumes prepared species datasets and schedules downstream tasks by query and domain. The implementation is intended for local workstations and high-performance computing environments; users can adapt the provided local and Slurm profiles to their own execution systems.\n\n**Figure 1. REACTR workflow structure.** The rule graph shows the dataset-preparation and query-analysis stages; optional outputs are conditional on configuration and dependencies.\n\n![REACTR main workflow rule graph](../diagrams/MainPipelineRuleGraph.svg)\n\n

### Principal modules, inputs and outputs

| Module | Principal input | Main operation | Representative output |
| --- | --- | --- | --- |
| Dataset acquisition and preparation | NCBI Assembly accessions; genome, proteome and annotation packages | Download, checksum, parse GFF3, reconstruct CDS, prepare databases and identifiers | `data/genome/{group}/`, `data/proteome/{group}/`, provenance manifests |
| Similarity and domain search | Query protein FASTA; prepared proteomes; Pfam HMM library | Protein similarity search and profile-HMM domain detection | Query-scoped BLAST/DIAMOND tables, domain FASTA files and status records |
| Alignment and phylogeny | Domain-filtered protein FASTA | Multiple-sequence alignment and tree inference | Aligned FASTA, tree files and tool logs |
| Comparative genomic context | Gene annotations, protein similarities and species maps | Within- and between-species synteny/collinearity analysis | MCScanX tables, collinearity files and gene-classification outputs |
| Gene characterization | GFF3, genome/CDS/protein sequences and query/domain results | Annotation, gene-structure, promoter, sequence-property and primer analyses | GFF3/TSV/FASTA reports, plots and candidate-primer files |
| Run provenance and reporting | Configuration, input manifests, execution logs and outputs | Record inputs, checksums, workflow/software metadata and stage outcomes | JSON provenance manifests, Markdown/JSON run reports |

## Input data and execution

A normal reproducible run requires explicit NCBI Assembly accessions for the base and target species and one or more named protein FASTA queries. Users may additionally specify taxonomy identifiers, an isoform policy, search thresholds, database versions, resource settings and optional phylogeny parameters. Network access is required for initial retrieval of NCBI datasets and external assets; previously prepared resources may be reused where the documented paths and checksums match.

The recommended configuration file is `config/config.yaml`. Users should replace the example species selectors and query records with those for their study, then validate the edited configuration before launching a full run. Explicit accessions are recommended because taxonomy-based discovery can be ambiguous when multiple assemblies are available.

A typical installation and execution sequence is:

```bash
git clone https://github.com/natlee-the-anteel/reactrv1.0.git
cd reactrv1.0
bash setup.sh
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate reactr
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 8 --dry-run
snakemake -s workflow/Snakefile --use-conda --conda-frontend mamba --cores 8
```

The installer creates the controller environment and provisions the pinned external assets described in the installation documentation. Snakemake creates the focused rule environments when required. For a clean offline check that does not download genomes or external databases, users can run:

```bash
snakemake -s .test/fixture/Snakefile -c 1 -d .test/fixture --forceall
cat .test/fixture/results/summary.txt
```

This small fixture verifies deterministic workflow execution and is not a substitute for a full biological analysis. The repository also contains unit-test fixtures for sequence mapping, reference comparisons and configuration handling. The user manual and test instructions are provided with the source package.

Principal outputs are organized by species under `data/genome/{group}/` and `data/proteome/{group}/`, and by query under `output/{query}/`. Genome directories contain downloaded and processed annotations, reconstructed CDS, indexes and provenance records. Query directories contain enabled similarity, domain, alignment, tree, annotation, visualization, primer and other analysis outputs. A run report can be generated after both assembly provenance manifests are present. Output filenames and the availability of optional artifacts depend on configuration and installed tools.

## Demonstration using Arabidopsis and rice

The workflow was demonstrated with *A. thaliana* as the base/reference species (NCBI taxonomy identifier 3702; RefSeq assembly GCF_000001735.4) and *O. sativa* subsp. *japonica* as the target species (taxonomy identifier 39947; assembly GCF_001433935.1). The study used explicit assembly accessions and a frozen OrthoDB v11.0 reference context (Kuznetsov et al. 2023). The full Snakemake execution completed 2,456 of 2,456 scheduled steps. Its input manifests, logs, environment records and output archives are linked from the project documentation and supplementary-material map.

The reference comparison used OrthoDB v11.0 at the Viridiplantae level (NCBI taxon 33090), not a species-specific or narrow clade-level group set. The versioned `/v11/` API returned 8,559 candidate groups containing the study taxa. Candidates were inspected in stable lexicographic group-ID order until 20 qualified groups had complete, uniquely mapped members from both *A. thaliana* and rice; 26 candidates were inspected, six were excluded, and 8,533 candidates remained unexamined. This is a deterministic first-20-qualifying pilot, not a random or exhaustive sample. For each qualifying group, the query was one Arabidopsis representative: the longest complete sequence that mapped uniquely to the frozen NCBI proteome, with accession as the tie-breaker. The selected 20 representatives are recorded in `study/data/processed/orthodb_reference.tsv` and `query_families.fasta`.

The reported target predictions were extracted from the actual target BLASTP tables. The target search used E-value at most `1e-10`, minimum identity 15%, and retained up to five best hits per query (with `-max_target_seqs 1000` supplied to BLASTP before the per-query selection). No query- or subject-coverage threshold was applied in this search. The evaluation therefore describes a BLASTP-only screen against a fixed OrthoDB query set; it does not represent a consensus of BLASTP, DIAMOND and HMMER. DIAMOND is used separately for directed base/target proteome comparisons and MCScanX synteny inputs; HMMER/Pfam results are a separate domain-evidence stream. These signals are not currently combined into one ranked or thresholded candidate decision.

Across the 20 evaluated groups, the archived run produced 69 distinct rice protein accessions, all of which mapped uniquely to the checksum-verified rice proteome. At the protein-accession level, 37 predictions agreed with the uniquely mapped OrthoDB rice membership set, 32 were outside that set and four reference proteins were not recovered (TP=37, FP=32, FN=4; micro-precision 0.536, recall 0.902 and F1 0.673; macro-F1 0.698). Nine OrthoDB rice reference-member records were separately unmapped or ambiguous in the source mapping table; they are not the same as the four FN. The reference-member exceptions include exact-sequence matches to multiple NCBI accessions and one incomplete sequence, so the scoring denominator reflects only unique reference mappings.

A post hoc review of the 32 outside-group accessions using their BLAST HSPs, rice protein annotations and GFF3 gene/transcript identifiers classified 13 as annotated related-family members or probable paralogs, 10 as low-identity/partial shared-domain or remote-homology matches, three as additional transcript isoforms at loci already represented among the OrthoDB positives, one as a plausible family member omitted because its OrthoDB reference sequence was incomplete, one as a short local match that is insufficient to assign family membership, and four as unresolved partial matches. The complete record-level table is provided in `study/results/publication_evidence/run20/orthology/discordant_hit_review.tsv`. These are provisional annotation-based categories, not experimentally established orthology/paralogy assignments; they explain why “outside the OrthoDB set” should not be equated with a biologically proven false positive.

Collapsing predictions and reference members to rice gene IDs in the frozen GFF3 reduces the same 69 protein records to 57 gene-level candidates. Under this alternative counting unit, the counts are TP=37, FP=20 and FN=4 (precision 0.649, recall 0.902 and F1 0.755). This sensitivity analysis removes accession-level transcript redundancy but does not change the sampling design, resolve partial-homology cases or turn OrthoDB into biological ground truth. Both protein-level and gene-level counts are retained because they answer different questions.\n\n**Figure 2. Per-group OrthoDB pilot F1 scores.** Scores summarize concordance with the uniquely mapped rice-side members in the selected 20-group pilot; this is not a biological accuracy benchmark.\n\n![OrthoDB pilot per-group F1](../../study/results/publication_evidence/run20/plots/orthodb_per_group_f1.svg)\n\n

A separate consistency analysis compared reconstructed coding sequences with NCBI CDS records from the same specified assemblies. In the prediction-to-reference direction, all 90,836 reconstructed CDS predictions mapped uniquely to NCBI records, and 90,835 were exact nucleotide matches (99.9989%); one Arabidopsis sequence differed by at least one nucleotide. In the reference-to-prediction direction, nine NCBI CDS records had no corresponding prediction mapping (four Arabidopsis and five rice). Thus the prediction set did not omit unmatched predictions, but the two reference sets were not completely recovered. The source table reports both denominators: Arabidopsis 48,261 predictions versus 48,265 references; rice 42,575 versus 42,580. Additional frame, stop-codon, translation and crosswalk exception categories are retained and may overlap. Because the comparison uses records from the same assemblies, it assesses reconstruction consistency rather than independent biological correctness.

A controlled execution benchmark evaluated nested 1-, 5- and 20-family workloads, with three four-core replicates per workload, using the same pre-staged Arabidopsis–rice reference data and fresh work directories. All nine replicates completed their scheduled steps (571, 1,226 and 2,454 steps). Median timed execution was 79.0, 112.7 and 192.4 min, with median sampled peak aggregate RSS of 7.66, 8.33 and 8.59 GiB, respectively; median output footprints were 0.147, 0.270 and 0.519 GB. The run timer excluded archive download, input staging, Conda and external-asset setup, query/config generation, dry-run and report generation. The comparatively modest increase from one to 20 families is consistent with the shared reference preparation being staged once and reused across the nested query workloads; it is not evidence that each additional family is computationally free. Runs used GitHub-hosted Ubuntu runners whose CPU models varied, and external-asset cache state differed between the small and larger workloads. These are descriptive measurements, not a hardware-controlled scaling law or performance guarantee. The benchmark protocol and all nine raw records are archived in `docs/benchmarks.md` and the release listed in the supplementary-material map.

## Use of generative AI tools

During preparation of this Computer Note, ChatGPT (OpenAI) was used to inspect and summarize repository documentation and archived workflow-evidence records and to assist with restructuring and editing manuscript prose. It did not generate sequence data, execute REACTR analyses, or create the reported computational outputs. The author remains responsible for verifying every statement, citation and interpretation and for the final submitted text. The author should confirm that this statement accurately reflects the use of the tool before submission.

## Limitations and appropriate interpretation

REACTR integrates programs and reference resources with different data models, assumptions and licensing terms. The exact set of executed analyses depends on the configuration and available dependencies. Similarity-search and domain-search thresholds affect which candidates are retained; an absent output may reflect a skipped or unavailable stage rather than a biological negative. Users should inspect logs and status records before drawing conclusions.

The Arabidopsis–rice demonstration currently provides a reproducible software-execution example, an OrthoDB screening pilot and a same-assembly CDS reconstruction-consistency check. It is not yet a curated biological gene-family case study in which one well-characterized family is followed through alignment, tree inference, synteny and gene-structure interpretation and compared with a published membership set. The repository has rules for those analysis types, but the 2,456-step run count is a workflow execution result and must not be presented as evidence that each of those biological outputs was produced or validated. A full family-level worked example and a randomized larger OrthoDB sample remain pre-submission evidence gaps. The current 20-group comparison does not establish unbiased sensitivity or specificity. The same-assembly CDS comparison checks consistency with NCBI records and does not provide independent validation of gene function. No wet-lab or experimental functional validation is claimed, and the project has not commissioned an independent audit or third-party reproduction.

The offline fixture under `.test/fixture/` is deliberately synthetic: its Snakemake file counts the records in a small TSV and writes a summary. It confirms that a minimal Snakemake fixture can execute, but it does not invoke REACTR's biological search, HMMER, alignment, phylogeny, synteny, promoter or primer modules. The unit/regression suite tests selected parsers, transforms, configuration and workflow contracts; it also does not replace biological validation.

The archived full-study run records NCBI Datasets CLI 18.30.1, whereas the separate dataset-freeze specification and later reference retrieval record 18.44.1. These records refer to different acquisition stages and are preserved as a provenance discrepancy; they should not be collapsed into a single claimed version. The historical full-study archive also does not contain a complete resolved package export for every rule environment. MEME Suite 5.5.9 is declared in the workflow environment, but the executable version was not captured in the historical full-study run. The software inventory identifies observed runtime versions separately from configuration pins.

## Data availability

The frozen study-input manifests, checksum lists and compact analysis summaries are committed under the repository's study/ directory. The full workflow archive is available as [reactr-study-run-51241420309-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-run-51241420309-1). The raw OrthoDB v11 API-response archive and evaluation are available as [reactr-orthodb-v11-raw-51658154662-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-v11-raw-51658154662-1) and [reactr-orthodb-evaluation-51241420309-1-51470064884](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-orthodb-evaluation-51241420309-1-51470064884), respectively. The same-assembly CDS comparison is archived as [reactr-study-evaluation-51241420309-1-workflow-51473356590](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-study-evaluation-51241420309-1-workflow-51473356590), and the nine-replicate benchmark is archived as [reactr-benchmarks-51492873066-1](https://github.com/natlee-the-anteel/reactrv1.0/releases/tag/reactr-benchmarks-51492873066-1). The repository's supplementary-material map identifies the relevant manifests, compact outputs and checksums. These records are preserved as separate evidence packages because they originate from different workflow revisions.

## Software availability

REACTR source code is publicly available at [https://github.com/natlee-the-anteel/reactrv1.0](https://github.com/natlee-the-anteel/reactrv1.0) under the MIT License. The repository includes the Snakemake workflow, installation and configuration documentation, a standalone user manual, test code and deterministic test fixtures. The full Arabidopsis–rice execution reported here used source commit `1e9e0d17b9a357dac9a4b14425139aa04ea67a1a`; the later controlled benchmark used commit `c270ec0dc9923c104bb9ebb516c0866c1867ffc3`. These evidence packages therefore do not describe one identical software revision. To inspect the exact full-study source, clone the repository and check out that commit explicitly; do not use a moving `main` branch as a substitute for the historical run. The current `CITATION.cff` lists Zenodo DOI `10.5281/zenodo.18306541`, while an older README copy cited `10.5281/zenodo.21432121`. The live Zenodo metadata, DOI type and exact archived-source correspondence have not been verified in this review; neither identifier is claimed here as the confirmed archive of the evaluated code and results.

## Declarations

**Author contributions:** Nathan Lee: Conceptualization, Design, Methodology, Validation, Investigation, Writing – Original Draft, Review & Editing.

**Funding:** None.

**Competing interests:** The author declares no competing interests.

**Acknowledgements:** TODO.

## References

Fatima K, Hu H, ul Qamar MT (2025) PangenePro: an automated pipeline for rapid identification and classification of gene family members. Bioinformatics Advances 5:vbaf159. https://doi.org/10.1093/bioadv/vbaf159

Parajuli S, Adhikari B, Fennell A, Nepal MP (2026) PhytoFam: a Nextflow pipeline for genome-wide analysis of plant gene families. bioRxiv 2026.07.23.740317. https://doi.org/10.64898/2026.07.23.740317

Wafula EK, Zhang H, Von Kuster G, Leebens-Mack J, Honaas L, dePamphilis CW (2023) PlantTribes2: tools for comparative gene family analysis in plant genomics. Front Plant Sci 13:1011199. https://doi.org/10.3389/fpls.2022.1011199

GWIscan (accessed 25 December 2026) Genome-Wide Identification scan: software documentation and source code. https://github.com/beavenmanjengwa/gwiscan

Bailey TL, Johnson J, Grant CE, Noble WS (2015) The MEME Suite. Nucleic Acids Res 43:W39–W49. https://doi.org/10.1093/nar/gkv416

Buchfink B, Reuter K, Drost H-G (2021) Sensitive protein alignments at tree-of-life scale using DIAMOND. Nat Methods 18:366–368. https://doi.org/10.1038/s41592-021-01101-x

Camacho C, Coulouris G, Avagyan V, Ma N, Papadopoulos J, Bealer K et al. (2009) BLAST+: architecture and applications. BMC Bioinformatics 10:421. https://doi.org/10.1186/1471-2105-10-421

Eddy SR (2011) Accelerated profile HMM searches. PLoS Comput Biol 7:e1002195. https://doi.org/10.1371/journal.pcbi.1002195

Edgar RC (2022) Muscle5: high-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nat Commun 13:6968. https://doi.org/10.1038/s41467-022-34630-w

Köster J, Rahmann S (2012) Snakemake—a scalable bioinformatics workflow engine. Bioinformatics 28:2520–2522. https://doi.org/10.1093/bioinformatics/bts480

Kuznetsov D, Tegenfeldt F, Manni M, Seppey M, Berkeley M, Kriventseva EV et al. (2023) OrthoDB v11: annotation of orthologs in the widest sampling of organismal diversity. Nucleic Acids Res 51:D445–D451. https://doi.org/10.1093/nar/gkac998

Mistry J, Chuguransky S, Williams L, Qureshi M, Salazar GA, Sonnhammer ELL et al. (2021) Pfam: the protein families database in 2021. Nucleic Acids Res 49:D412–D419. https://doi.org/10.1093/nar/gkaa913

O'Leary NA, Cox E, Holmes JB, Anderson WR, Falk R, Hem V et al. (2024) Exploring and retrieving sequence and metadata for species across the tree of life with NCBI Datasets. Sci Data 11:732. https://doi.org/10.1038/s41597-024-03571-y

Wang Y, Tang H, DeBarry JD, Tan X, Li J, Wang X et al. (2012) MCScanX: a toolkit for detection and evolutionary analysis of gene synteny and collinearity. Nucleic Acids Res 40:e49. https://doi.org/10.1093/nar/gkr1293

Wong TKF, Ly-Trong N, Ren H, Demotte P, Baños H, Roger AJ et al. (2026) IQ-TREE 3: phylogenomic inference software using complex evolutionary models. Mol Biol Evol 43:msag117. https://doi.org/10.1093/molbev/msag117
