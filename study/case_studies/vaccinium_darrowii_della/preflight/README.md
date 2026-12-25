# NCBI assembly preflight evidence

**Result: PASS**  
**Preflight workflow:** [#51842720447](https://github.com/natlee-the-anteel/reactrv1.0/actions/runs/51842720447)  
**Workflow source commit:** `dccf606eb6360b666386912ac005c64ff5636f2f`  
**NCBI Datasets CLI:** `18.44.1`  
**Artifact:** `reactr-della-assembly-preflight-dccf606eb6360b666386912ac005c64ff5636f2f` (Actions artifact #17869783893)  
**Artifact ZIP SHA-256:** `6a252c980b5c592c079ad58c077cae13677f72454bb35c50a205cc979160d73d`  
**Artifact retention expiry:** 2027-03-25

The workflow requested `genome,protein,gff3` for each explicit accession. Both NCBI Datasets downloads succeeded, and the package ZIPs contained all three required asset classes.

| Role | Organism / accession | Download ZIP bytes | Package SHA-256 | Genome FASTA | Protein FASTA | GFF3 |
|---|---|---:|---|---:|---:|---:|
| Base | *Arabidopsis thaliana*, GCA_000001735.2 | 67,540,449 | `bdffd3dae64eef4e713a29e35c9fb8f80341c12e73f0075e3823ab4627c5e804` | Present | Present | Present |
| Target | *Vaccinium darrowii*, GCA_020921065.1 | 197,625,390 | `b7f33c34fbeb33c2d4542b4f358906b8bf0bef3937c480c24d8a53e90c73c11e` | Present | Present | Present |

## NCBI data-report details

### Base: *Arabidopsis thaliana*

- Taxonomy ID: 3702
- Assembly name: `TAIR10.1`; chromosome level; GenBank accession `GCA_000001735.2`
- Paired RefSeq accession: `GCF_000001735.4`
- Annotation provider: The Arabidopsis Information Resource (TAIR)
- Annotation release date: 2025-06-24
- Protein-coding gene count in the NCBI report: 27,549
- BioProject: `PRJNA10719`

### Target: *Vaccinium darrowii*

- Taxonomy ID: 229202
- Assembly name: `USDA_Vadar_1.0_pri`; chromosome level; 12 chromosomes
- GenBank accession: `GCA_020921065.1`
- Annotation provider: Hulse-KempLab
- Annotation release date: 2021-11-22
- Protein-coding gene count in the NCBI report: 34,806
- BioProject: `PRJNA706655`
- BioSample: `SAMN18139397`; sample metadata reports an F1 hybrid (`NJ 8807/NJ 8810`), with biomaterial provider USDA-ARS.

## Interpretation and limits

This PASS establishes that NCBI Datasets can provide the exact genome/proteome/GFF3 file types required by the workflow for both pinned accessions. It does not establish that the workflow completes or that the predicted DELLA family members are correct.

The NCBI *V. darrowii* assembly is described as an F1 hybrid from NJ 8807/NJ 8810. The 2024 published DELLA study describes plant material from the cultivar ‘O’Neal’ for its expression experiments and uses Phytozome-style model IDs. Thus the published identifiers and the selected NCBI annotation must be reconciled through protein/CDS sequence and coordinate crosswalks; do not assume identical cultivar, genome model, or gene IDs. The NCBI annotation's release date and provider are part of the frozen provenance.

The artifact ZIP is a temporary Actions object, not the durable scientific archive. Preserve its exact preflight evidence and checksum with the final case-study package before the 2027-03-25 expiration.
