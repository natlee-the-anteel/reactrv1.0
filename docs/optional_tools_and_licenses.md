# Optional tools, databases, and licenses

REACTR's base runtime and optional analysis tools have different installation
and licensing requirements. Review upstream terms before downloading or using
third-party software and databases in a research or commercial setting.

| Component | Purpose | Installation / licensing note |
| --- | --- | --- |
| NCBI Datasets CLI | Genome, proteome, and annotation retrieval | Public NCBI service; observe NCBI usage policies and cite source assemblies. |
| Pfam | Protein family HMM database | Installer pins Pfam 39.0 and verifies the archive checksum. Cite the database release used. |
| MCScanX | Synteny and collinearity | Pinned upstream commit is built by the installer; retain its version in provenance. |
| FlashFry | CRISPR guide discovery/scoring | Pinned release is downloaded by setup; review upstream license and cite it. |
| DeepLoc2 | Protein subcellular localization | Optional; requires a separate academic license/access from DTU and is not installed automatically. |
| MEME Suite, IQ-TREE, BLAST, HMMER, MUSCLE, GMAP, Primer3, EMBOSS | Optional analysis stages | Installed through the documented Conda/runtime environment where available; review each upstream license and citation requirements. |

Do not redistribute licensed binaries, restricted datasets, or database
archives unless their terms permit it. Record exact software/database versions
for reproducibility. The repository's MIT license applies to this repository's
own code; it does not override third-party licenses.
