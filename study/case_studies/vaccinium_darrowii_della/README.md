# Curated DELLA family case study: *Arabidopsis thaliana* → *Vaccinium darrowii*

**Status: case selected; assembly preflight and end-to-end execution pending.** This document freezes the biological question and the external reference criteria. It does not claim that REACTR has yet recovered the family or reproduced the published analysis.

## Why this family

A peer-reviewed study by Zhou et al. identified exactly three *V. darrowii* DELLA proteins, named VdDELLA1–3, and reported their sequence lengths, conserved DELLA/GRAS domains, chromosomal distribution and phylogenetic group assignments. The published data are suitable for a targeted case study because the five *A. thaliana* DELLA query proteins are already the five-entry query set in the REACTR root configuration. The paper's article and Supplementary Material 1 (Table S1, protein sequences used in its phylogenetic analysis) are the external reference sources.

Reference:
- Zhou H, Wang Y, Wang X, Cheng R, Zhang H, Yang L. 2024. “Genome-wide characterization of DELLA gene family in blueberry (*Vaccinium darrowii*) and their expression profiles in development and response to abiotic stress.” *BMC Genomics* 25:815. DOI: [10.1186/s12864-024-10721-4](https://doi.org/10.1186/s12864-024-10721-4). PMID 39210263; PMCID PMC11360860.
- The paper reports VdDELLA1–3 with both an N-terminal DELLA domain and C-terminal GRAS domain, distributed across chromosomes 2, 7 and 8. It assigns the three proteins to Groups I, II and IV respectively. Its Table 1 gene identifiers and length values are listed below.
- Its Methods describe BLAST screening with five Arabidopsis DELLA proteins, HMMER3.0 against Pfam PF12041, domain confirmation and a neighbor-joining analysis with 1,000 bootstrap replicates. This is a published comparison, not an independent validation of the REACTR implementation.

## Frozen comparison design

| Role | Organism | Taxonomy ID | Assembly accession | Notes |
| --- | --- | ---: | --- | --- |
| Base / query | *Arabidopsis thaliana* | 3702 | GCA_000001735.2 | TAIR10 GenBank assembly; explicitly pinned in both config.yaml copies. |
| Target | *Vaccinium darrowii* | 229202 | GCA_020921065.1 | USDA_Vadar_1.0_pri, primary assembly; explicitly pinned in both config.yaml copies. |

The target taxon identifier in the existing configuration was 2229202, which does not match the taxonomy ID reported for *V. darrowii*. It has been corrected to 229202 in both config.yaml and config/config.yaml. Assembly accessions take precedence in the download rule, but the taxon field is still written to the per-assembly provenance record and must be accurate.

**Important assembly/annotation caveat:** the 2024 DELLA paper labels its *V. darrowii* models with Phytozome-style IDs (Vadar_g...). Its paper links the underlying genome to the 2022 chromosome-level *V. darrowii* assembly publication. The current configuration uses the GenBank accession GCA_020921065.1; its annotation release, protein export and sequence correspondence to the older Phytozome model set must be checked from the downloaded bundle. Do not assume that a Vadar_g... identifier will occur verbatim in the current GFF3, or that the assembly/annotation are byte-identical to the paper's source files. Record crosswalks by sequence alignment and coordinates, and retain ambiguous/unmapped cases.

## External reference membership

| Published name | Published target gene ID | CDS length (nt) | Protein length (aa) | Published phylogeny group |
| --- | --- | ---: | ---: | --- |
| VdDELLA1 | Vadar_g43345 | 1,686 | 562 | I; clusters with *Lactuca sativa* LsDELLA1/2 |
| VdDELLA2 | Vadar_g19556 | 1,746 | 582 | II; clusters with *Solanum lycopersicum* SlDELLA |
| VdDELLA3 | Vadar_g25664 | 1,626 | 542 | IV; clusters with *Malus domestica* MdRGL3a/b |

The table values are transcribed from the published Table 1. The article's adjacent narrative gives a different protein-length range (541–581 aa), so the sequence records in Supplementary Material 1 must be used to reconcile that discrepancy before final quantitative comparison. The reported lengths are reference expectations, not hard exclusion thresholds for a different annotation release.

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

The dedicated workflow is `.github/workflows/della-assembly-preflight.yml`. It is an availability and metadata check, not a whole REACTR analysis. **Merging the corrected configuration/workflow to `main` triggers the preflight automatically.** A successful preflight on `main` automatically starts **Test Linux Full Pipeline** on that same source commit; a failed/blocked preflight does not start the biological run. For a repeat availability check, use **Actions → DELLA case-study assembly preflight → Run workflow**. The preflight uses NCBI Datasets CLI 18.44.1 and requests the exact pinned accessions. Its evidence artifact retains package SHA-256 values, byte counts, file-type presence checks, package catalogs and assembly reports; the large downloaded ZIP bundles are removed before upload.

A **PASS** requires both accessions to provide genome FASTA, protein FASTA and GFF3. A BLOCKED result means the full run must not start against an incomplete NCBI bundle. In that case, a separately sourced annotation/proteome bundle needs a primary-provider URL, release/version, checksum, coordinate compatibility check and license/attribution record.

After a PASS, use the existing **Test Linux Full Pipeline** workflow (manual dispatch only) to execute the configured workflow. It uploads the `output/` tree for limited retention. Preserve a separate checksum manifest for the relevant `data/` inputs, provenance records and complete output package before treating the run as a durable publication archive.


## Verified NCBI preflight result

The first preflight completed with **PASS** on 2026-12-25. The versioned report is in [`preflight/README.md`](preflight/README.md). Run [#51842720447](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51842720447) used NCBI Datasets CLI 18.44.1. The Arabidopsis package (`GCA_000001735.2`) was 67,540,449 bytes with SHA-256 `bdffd3dae64eef4e713a29e35c9fb8f80341c12e73f0075e3823ab4627c5e804`; the *V. darrowii* package (`GCA_020921065.1`) was 197,625,390 bytes with SHA-256 `b7f33c34fbeb33c2d4542b4f358906b8bf0bef3937c480c24d8a53e90c73c11e`. Genome FASTA, protein FASTA and GFF3 were present in both packages.

**Biological identity caveat:** the selected NCBI *V. darrowii* assembly is an F1 hybrid (NJ 8807/NJ 8810), annotated by Hulse-KempLab (annotation release 2021-11-22). The 2024 paper's experimental material was cultivar ‘O’Neal’, while its reported VdDELLA gene IDs are Phytozome-style identifiers. The case study will therefore compare the three published reference proteins to the NCBI bundle by sequence and coordinates, recording exact, unique, partial, multiple and no-hit outcomes. The same-species label is not treated as proof of identical genotype or annotation.
