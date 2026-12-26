# Curated DELLA family case study: *Arabidopsis thaliana* → *Vaccinium darrowii*

**Status: NCBI assembly/supplement preflight passed; automated published-protein → NCBI proteome/GFF3 crosswalk passed; end-to-end biological execution is blocked before MainPipeline.** The latest full workflow attempt (#51868740379) stopped while creating the base-species BLAST database because `makeblastdb` was given an unsupported `-num_threads` option. The three reference proteins are now mapped exactly to unique NCBI target proteome entries and gene models, but REACTR's candidate search, domain analysis, alignment, tree, synteny and gene-structure stages have not yet completed.

## Why this family

A peer-reviewed study by Zhou et al. identified exactly three *V. darrowii* DELLA proteins, named VdDELLA1–3, and reported their sequence lengths, conserved DELLA/GRAS domains, chromosomal distribution and phylogenetic group assignments. The published data are suitable for a targeted case study because the five *A. thaliana* DELLA query proteins are already the five-entry query set in the REACTR root configuration. The paper's article and Supplementary Material 1 (Table S1, protein sequences used in its phylogenetic analysis) are the external reference sources.

Reference:
- Zhou H, Wang Y, Wang X, Cheng R, Zhang H, Yang L. 2024. “Genome-wide characterization of DELLA gene family in blueberry (*Vaccinium darrowii*) and their expression profiles in development and response to abiotic stress.” *BMC Genomics* 25:815. DOI: [10.1186/s12864-024-10721-4](https://doi.org/10.1186/s12864-024-10721-4). PMID 39210263; PMCID PMC11360860.
- The paper reports VdDELLA1–3 with both an N-terminal DELLA domain and C-terminal GRAS domain, distributed across chromosomes 2, 7 and 8. It assigns the three proteins to Groups I, II and IV respectively. Its Table 1 gene identifiers and length values are listed below.
- Its genome-based discovery used five Arabidopsis DELLA proteins as BLAST queries against the *V. darrowii* Phytozome database, HMMER 3.0 with Pfam DELLA profile PF12041, and CDD domain confirmation, followed by manual redundancy removal. Its tree was generated from a multiple sequence alignment with neighbor-joining in MEGA 7.0 and 1,000 bootstrap replicates. These are published reference methods, not independent validation of the REACTR implementation.

## Frozen comparison design

| Role | Organism | Taxonomy ID | Assembly accession | Notes |
| --- | --- | ---: | --- | --- |
| Base / query | *Arabidopsis thaliana* | 3702 | GCA_000001735.2 | TAIR10 GenBank assembly; explicitly pinned in both config.yaml copies. |
| Target | *Vaccinium darrowii* | 229202 | GCA_020921065.1 | USDA_Vadar_1.0_pri, primary assembly; explicitly pinned in both config.yaml copies. |

## Arabidopsis query reference mapping

The five query proteins embedded in `config.yaml` are the same Arabidopsis DELLA family members cited by Zhou et al. (2024). Their UniProt FASTA accessions are mapped below to the TAIR gene identifiers listed in that article's Data availability statement.

| Config FASTA header | DELLA name | TAIR locus | Role in published comparison |
| --- | --- | --- | --- |
| `Q9LQT8.1` | AtGAI | `At1g14920` | Arabidopsis query |
| `Q9SLH3.1` | AtRGA | `At2g01570` | Arabidopsis query |
| `Q9C8Y3.1` | AtRGL1 | `At1g66350` | Arabidopsis query |
| `Q8GXW1.2` | AtRGL2 | `At3g03450` | Arabidopsis query |
| `Q9LF53.1` | AtRGL3 | `At5g17490` | Arabidopsis query |

These mappings document query identity; they do not establish one-to-one orthology with a particular Vaccinium candidate. Candidate-level conclusions require the target BLAST, domain and sequence-crosswalk evidence described below.


The target taxon identifier in the existing configuration was 2229202, which does not match the taxonomy ID reported for *V. darrowii*. It has been corrected to 229202 in both config.yaml and config/config.yaml. Assembly accessions take precedence in the download rule, but the taxon field is still written to the per-assembly provenance record and must be accurate.

**Assembly/annotation crosswalk:** the 2021 *V. darrowii* reference-genome paper describes clone NJ8810/NJ8807, and the preflighted GenBank accession GCA_020921065.1 is the corresponding `USDA_Vadar_1.0_pri` primary assembly. The 2024 DELLA article uses Phytozome-style gene IDs (Vadar_g...). Even if the genome assembly is the same, the annotation release, transcript models and sequence exports may differ. The selected NCBI package reports Hulse-KempLab annotation release 2021-11-22. Do not assume a Vadar_g... identifier occurs verbatim in the GenBank GFF3; map each published sequence to the current protein/CDS and gene/transcript models, and retain exact, unique, partial, multiple and no-hit outcomes.

## External reference membership

| Published name | Published target gene ID | CDS length (nt) | Protein length (aa) | Published phylogeny group |
| --- | --- | ---: | ---: | --- |
| VdDELLA1 | Vadar_g43345 | 1,686 | 562 | I; clusters with *Lactuca sativa* LsDELLA1/2 |
| VdDELLA2 | Vadar_g19556 | 1,746 | 582 | II; clusters with *Solanum lycopersicum* SlDELLA |
| VdDELLA3 | Vadar_g25664 | 1,626 | 542 | IV; clusters with *Malus domestica* MdRGL3a/b |

The table values are transcribed from the published Table 1. The article's adjacent narrative gives a protein-length range of 541–581 aa, inconsistent with Table 1's 582-aa value for VdDELLA2. Supplementary Material 1 (Table S1) includes the protein sequences used for the article's phylogeny; derive lengths directly from those sequence records before final quantitative comparison. Treat Table 1 as a published summary, not a hard exclusion threshold for another annotation release.

### Verified Supplementary Material 1 sequence records

Supplementary Material 1 was retrieved unchanged from the NCBI PMC Article Datasets Cloud Service for article version `PMC11360860.1` (DOI `10.1186/s12864-024-10721-4`). The PMC metadata identifies the article as non-manuscript, in the Open Access subset, with license code `CC BY-NC-ND`. The original workbook is retained unchanged in the preflight Actions artifact; do not distribute modified copies of the workbook.

- File: `12864_2024_10721_MOESM1_ESM.xlsx`
- File size: 19,888 bytes
- NCBI metadata MD5: `d1d59ab93b7b574dab328d89912562a0` (verified against the downloaded file)
- SHA-256: `d2d909e3e45b890b3111c301b34e700a38d4e515b41975d72e928111d08efd9c`
- Source: `https://pmc-oa-opendata.s3.amazonaws.com/PMC11360860.1/12864_2024_10721_MOESM1_ESM.xlsx?md5=d1d59ab93b7b574dab328d89912562a0`

Table S1 sequences have the following lengths and SHA-256 digests:

| Published protein | Table S1 length (aa) | Sequence SHA-256 |
| --- | ---: | --- |
| VdDELLA1 | 561 | `c8d4ca46882d856dfd169c2e72aa13b0884ac577f2411b8d147e65cf61c636d0` |
| VdDELLA2 | 581 | `d29ee6a217dc5e5bd146f0e66229c715f59757a4cca1c992cd5c7b6d90aafe87` |
| VdDELLA3 | 541 | `ff756863c7b74c0ec1bdf309cefc2ef0c1b91430fe51b84ef1c78f0fbb81fd4b` |

These sequence lengths match the article's narrative range of 541–581 aa, but are one residue shorter than all three corresponding Table 1 lengths (562, 582 and 542 aa). For sequence matching and any length-based comparison, use the measured Table S1 sequence lengths and retain the Table 1 values as the separately reported publication values. Do not silently reconcile the one-residue discrepancy.


## Verified published-protein to NCBI locus crosswalk

An initial independent sequence crosswalk was computed from the pinned NCBI target proteome/GFF3 downloaded in run [#51860265181](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51860265181). The same operation is now executed automatically by the main-branch full-pipeline workflow after the dataset-loading step, using the unchanged Supplementary Material 1 workbook retrieved during preflight. In run [#51868740379](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379), source commit `417255a4cda1caf65e6188cf030ad0fef655ac0a`, the automated crosswalk completed with overall status **PASS** even though the preceding dataset-loader step later failed at base-species `makeblastdb`. The crosswalk report and inputs are preserved in diagnostic artifact [#17884635545](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17884635545). It establishes published-protein identity and unique locus mapping in the pinned NCBI target dataset; it does **not** mean REACTR's full discovery/characterization pipeline completed.

| Published DELLA | Published locus ID | Table S1 length (aa) | NCBI protein ID | NCBI transcript ID | NCBI gene ID | NCBI locus tag | Chromosome accession | Gene coordinates (1-based inclusive) | Strand |
|---|---|---:|---|---|---|---|---|---|---|
| VdDELLA1 | `Vadar_g43345` | 561 | `KAH7834344.1` | `rna-Vadar_g43345` | `gene-Vadar_015073` | `Vadar_015073` | `CM037152.1` | 8,550,901–8,552,586 | + |
| VdDELLA2 | `Vadar_g19556` | 581 | `KAH7851477.1` | `rna-Vadar_g19556` | `gene-Vadar_012174` | `Vadar_012174` | `CM037158.1` | 2,310,817–2,312,562 | + |
| VdDELLA3 | `Vadar_g25664` | 541 | `KAH7850284.1` | `rna-Vadar_g25664` | `gene-Vadar_030397` | `Vadar_030397` | `CM037157.1` | 34,175,947–34,177,572 | - |

All three published Table S1 proteins have **one exact, unique match** in the 34,806-record NCBI target proteome: 100% sequence identity with 100% query and subject coverage. Each matching protein ID resolves through CDS `protein_id` → transcript `Parent` → gene `Parent` to exactly one gene feature. The NCBI transcript IDs retain the published `Vadar_g...` identifier after the `rna-` prefix; the GFF3 `orig_transcript_id` values also contain those published IDs with the NCBI `gnl|WGS:JAFMTH|` prefix.

Input identities for this preliminary crosswalk:

- Published Table S1 workbook SHA-256: `d2d909e3e45b890b3111c301b34e700a38d4e515b41975d72e928111d08efd9c`.
- NCBI target protein FASTA SHA-256: `56fd558e696244be4c70a3963e5ff86eee8d766aaf38fde53ef7e845c7100eb7`.
- NCBI target GFF3 SHA-256: `731074b6abe8abc7cce72358d63864aa1f04a4e56603963a0f3155df42324cdb`.

The reproducible implementation is `scripts/della_sequence_crosswalk.py`. The workflow's non-blocking diagnostic step ran it against the unchanged workbook downloaded in preflight and archived a TSV, JSON manifest and execution status under `case-study-provenance/published-della-crosswalk/`. It records a separate `EXACT_UNIQUE`/multiple/no-exact sequence status and a unique/ambiguous GFF3 locus status. A `REVIEW` result is retained as evidence and does not stop the main analysis. In this run, all three sequences were `EXACT_UNIQUE` and all three gene mappings were unique.

This confirms recovery/identity of the three **published reference proteins in the NCBI target dataset**. It does not replace the REACTR BLAST/HMMER evidence, MSA/tree, gene-structure, synteny or independent-orthology analyses still required below.

## Published reference method and comparison boundary

The 2024 study's phylogeny contains DELLA proteins from ten species and divides them into four groups of 15, 10, 5 and 8 members. It places VdDELLA1 in Group I with *Lactuca sativa* LsDELLA1/2; VdDELLA2 in Group II with *Solanum lycopersicum* SlDELLA; and VdDELLA3 in Group IV with *Malus domestica* MdRGL3a/b. Its tree was inferred by neighbor-joining in MEGA 7.0 with 1,000 bootstrap replicates. REACTR's configured phylogeny uses IQ-TREE and ultrafast bootstrap replicates. The comparison should therefore focus on broad cluster membership and support patterns, not expect identical branch lengths or exact topology from different alignments, taxa and inference methods.

| Evidence element | Published 2024 study | Planned REACTR output |
|---|---|---|
| Query set | Five Arabidopsis DELLA proteins | The same five Arabidopsis DELLA queries already pinned in config |
| Target candidate screening | BLAST against Phytozome *V. darrowii* database; HMMER 3.0/PF12041; CDD domain confirmation; manual redundancy removal | Target BLASTP and separate HMMER/Pfam domain evidence; candidate filtering must be reported explicitly |
| Domain architecture | N-terminal DELLA and C-terminal GRAS | HMMER domain hits plus candidate sequence review |
| Alignment/tree | Multiple sequence alignment; MEGA 7.0 neighbor-joining; 1,000 bootstrap replicates | REACTR MSA and IQ-TREE phylogeny; report actual aligner, model, bootstrap type and seed/settings from outputs |
| Chromosome distribution | VdDELLA loci on chromosomes 2, 7 and 8 | GenBank GFF3 coordinate mapping and chromosome-context plot after locus crosswalk |
| Gene structure | Protein/CDS and gene-family characterization in published figures | REACTR gene-structure outputs mapped to the current NCBI annotation |
| Functional expression | qRT-PCR in leaves, stems, flowers and fruit; article Figure 6 specifies three-year-old ‘O’Neal’ plants | Not reproduced by this computational case study; do not imply that REACTR validates expression or cultivar-level function |

**Plant-material distinction:** the article's gene-family identification is based on the *V. darrowii* genome resource. Its tissue-expression section separately identifies three-year-old ‘O’Neal’ plants as the qRT-PCR material. This case study compares reference gene/protein sequences and computational annotations; it does not treat those expression data as experimental validation in the NJ8810/NJ8807 reference-genome clone or in the NCBI-predicted loci.

**CDS reconstruction caveat in the pinned TAIR10.1 annotation:** the NCBI GFF3 includes chloroplast `rps12` protein `BAA84409.1` as a trans-spliced CDS with one `-` segment and two `?` strand segments (GFF3 lines 185, 334 and 335 in the retrieved annotation). Its orientation cannot be inferred from those records, so REACTR must not synthesize that CDS by guessing. The reconstruction code quarantines this protein and records all component lines and strand values in the strand-conflict report. The same GFF3 includes an alternative rps12 protein record, `BAA84432.1`, with three consistently `-` segments (lines 186, 244 and 245); that reconstructable alternative remains eligible for CDS extraction. Neither protein is removed from the downloaded proteome or from protein-level BLAST/HMMER analysis.

## Planned analyses and acceptance evidence

1. **Input identity and provenance.** Record the actual NCBI Datasets CLI version, assembly data reports, package catalog, download timestamps, source URLs and SHA-256 digests for genome FASTA, protein FASTA and GFF3 of both assemblies. Verify that the requested GFF3 and protein files are present before launching the full DAG. Preserve the exact configuration and source commit.
2. **Candidate recovery.** Run the five AtDELLA queries against the pinned target proteome; retain BLASTP hits and HMMER/Pfam evidence separately. Confirm presence of the DELLA N-terminal and GRAS C-terminal architecture; keep partial and ambiguous matches visible rather than silently discarding them.
3. **Locus crosswalk.** Map the three published protein sequences (from the article supplement) to the current target proteome and then to GFF3 genes/transcripts/CDS. Record exact/unique, multiple, partial and no-hit outcomes. Do not equate a gene symbol with a current annotation ID without that crosswalk.
4. **Family characterization.** Generate the REACTR alignment and IQ-TREE phylogeny; report sequence membership, alignment length, model, bootstrap/support settings and tree file checksum. Compare the placements with the published grouping while noting the different taxa, alignment and inference method. Generate gene-structure and chromosomal-context evidence. Run and report the existing within-/between-species MCScanX workflows separately.
5. **Independent comparator.** Run OrthoFinder (preferred) on the same frozen base and target proteomes, or predefine a separate reciprocal-best-hit BLAST baseline if OrthoFinder cannot be installed reproducibly. Do not treat REACTR's own BLAST output as an independent comparator. Compare predicted candidate loci after harmonizing identifiers and counting units.
6. **Figures and reproducibility.** Generate a family summary figure from the frozen results and a case-study result table from versioned scripts. Archive the config, input manifest/checksums, logs, sequence crosswalk, candidate/domain tables, alignments, tree, MCScanX products, comparator outputs, plots and a machine-readable summary.

## Preflight gate and interpretation

The first operational gate is to verify that NCBI Datasets can supply genome, protein FASTA and GFF3 for both pinned GenBank accessions. NCBI notes that GenBank (GCA) assemblies can lack annotation, unlike RefSeq (GCF) assemblies; the availability of all requested files cannot be inferred from the accession alone. If the target NCBI bundle lacks protein or GFF3, stop rather than silently substituting an untracked Genome Warehouse/Phytozome file. A separately sourced annotation can be supported only after its provider, release, checksum, genome coordinate compatibility and license/attribution are explicitly frozen.

The three published DELLA loci are a curated, published family-membership reference, but they are not a complete benchmark of all REACTR use cases. Family-level sensitivity/precision, a larger random OrthoDB sample, and the independent orthology comparison remain separate acceptance items tracked in Issue #132.


## Running the preflight

The dedicated workflow is `.github/workflows/della-assembly-preflight.yml`. It checks input availability and metadata, not biological accuracy. It retrieves the unchanged published Supplementary Material 1 workbook (Table S1 protein sequences and Table S2 primers), verifies the XLSX archive and creates a sheet/row inventory. The main-branch preflight in run [#51868740379](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379) passed, parsed the supplement, and then called the reusable **Test Linux Full Pipeline** workflow from the same source commit. **Merging the corrected configuration/workflows to `main` triggers the preflight automatically.** For repeat availability checks, use **Actions → DELLA case-study assembly preflight → Run workflow**. The preflight uses NCBI Datasets CLI 18.44.1 and requests the exact pinned accessions. The preflight artifact [#17881395575](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17881395575) retains package SHA-256 values, byte counts, file-type checks, package catalogs, assembly reports, and the published supplement; large downloaded ZIP bundles are removed before upload.

A **PASS** requires both accessions to provide genome FASTA, protein FASTA and GFF3. A BLOCKED result means the full run must not start against an incomplete NCBI bundle. In that case, a separately sourced annotation/proteome bundle needs a primary-provider URL, release/version, checksum, coordinate compatibility check and license/attribution record.

After a PASS on `main`, the assembly-preflight workflow automatically calls the reusable **Test Linux Full Pipeline** workflow from the same commit. The full-pipeline workflow also supports `workflow_dispatch` for controlled reruns; manual dispatch is not the only route for the initial case-study run. Its Actions artifact retains `output/`, selected primary genome/proteome/annotation/CDS files, provenance manifests and logs for 90 days. This is temporary run evidence, not a durable publication archive; preserve a checksum-verified copy of the complete result package and its metadata before the Actions artifact expires.


## Verified NCBI preflight result

The main-branch NCBI preflight completed with **PASS** in run [#51868740379](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379), using NCBI Datasets CLI 18.44.1. Both frozen accessions supplied genome FASTA, protein FASTA and GFF3. The preflight also retrieved and parsed the published Supplementary Material 1 workbook from PMC article version `PMC11360860.1` and generated its Table S1/Table S2 inventory. The workbook is 19,888 bytes, MD5 `d1d59ab93b7b574dab328d89912562a0`, SHA-256 `d2d909e3e45b890b3111c301b34e700a38d4e515b41975d72e928111d08efd9c`. The corresponding NCBI preflight evidence is artifact [#17881395575](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17881395575). Its outer package ZIP hashes differ from an earlier preflight archive, so use the per-file SHA-256 values and embedded assembly/catalog metadata in the archived manifest rather than substituting the old ZIP checksums.

## Full-pipeline diagnostic result

The reusable full-study job in run [#51868740379](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379) completed dataset loading only partially: **24 of 40** loader tasks completed before the step `LoadDatasets_modules/05_proteome_prep.smk::make_proteome_db` failed. BLAST+ 2.16.0 reported `Error: Unknown argument: "num_threads"` because the rule passed a BLASTP threading option to `makeblastdb`, which does not support it. This failure is tracked in [Issue #141](https://github.com/natlee-the-anteel/reactrv1.0/issues/141) and proposed fix [PR #142](https://github.com/natlee-the-anteel/reactrv1.0/pull/142): remove the unsupported argument and expand regression coverage across all Snakemake files.

The base-species CDS reconstruction completed with explicit quarantine: strand-conflict records `BAA84409.1`, `DAB41492.3` and `DAB41493.3`, and coordinate-conflict record `DAB41494.3`. Target strand- and coordinate-conflict reports were empty. Protein FASTA records remain available for protein-level analyses; these are CDS reconstruction exceptions, not protein candidate exclusions. The detailed conflict JSON reports are retained in the diagnostic artifact.

The diagnostic crosswalk did run after the loader failure and passed for all three published DELLA proteins. However, **MainPipeline.smk pass 1 and pass 2 were not executed**. There are therefore no results yet from REACTR's configured target BLASTP/HMMER candidate screening, domain architecture, MSA, IQ-TREE, gene structure, MCScanX synteny/duplication, or independent OrthoFinder/RBH comparison. Do not describe the crosswalk as complete DELLA family recovery or as validation of those downstream modules.

Artifact [#17884635545](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51868740379/artifacts/17884635545) (289,123,853 bytes; downloaded ZIP SHA-256 `6a8a856ac45502b75ce9ede57686daafa5e7b4a533fde8756ff5f609e68bf6d2`) preserves the run manifest, source files, NCBI downloads, CDS reconstruction/conflict reports, crosswalk TSV/JSON/status and Snakemake log. It is a 90-day Actions artifact (expires 2027-03-26), not a durable release archive.

**Biological identity caveat:** the selected NCBI *V. darrowii* assembly is an F1 hybrid (NJ 8807/NJ 8810), annotated by Hulse-KempLab (annotation release 2021-11-22). The article's qRT-PCR tissue-expression samples were three-year-old ‘O’Neal’ plants; those expression samples are separate from its genome-based gene-family identification. The NCBI reference assembly is clone NJ8810/NJ8807, so expression findings are not transferred to that clone. The automated crosswalk has now compared all three published gene-family protein sequences with the GenBank NCBI target proteome and GFF3: each has one exact protein match and one unique gene mapping. CDS-level equivalence, family-wide candidate recovery and downstream gene-model characterization remain separate analyses; the crosswalk records exact, unique, partial, multiple and no-hit states explicitly.
