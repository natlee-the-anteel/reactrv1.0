# Public sequence reference fixture

This small fixture contains the first 60 nt of the cDNA and annotated CDS, plus the corresponding first 20 amino acids, for *Arabidopsis thaliana* AT1G01010.1 (NAC001). It is a deliberately partial model: it must not be interpreted as a complete transcript/CDS/protein or as a representative accuracy estimate.

The sequences are transcribed from the publicly displayed cDNA, CDS, and protein records on PlantTFDB/PlantRegMap (AT1G01010.1; source cross-references include GenBank AF439834.1 and BT001115.1, and RefSeq protein NP_171609.1): https://planttfdb.gao-lab.org/tf.php?did=AT1G01010.1&sp=Ath . The public page reports the Arabidopsis taxon (3702) and a 429-aa protein. NCBI's GenBank record BT001115.1 identifies the same locus and links the current RefSeq mRNA NM_099983.2: https://www.ncbi.nlm.nih.gov/nuccore/BT001115.1 .

Only short sequence excerpts are redistributed here for a software validation fixture. Verify the upstream record and its current version before using this fixture for scientific evaluation. The independent source records are not guaranteed to represent the same assembly annotation release; this fixture checks sequence normalization and translation only. It does not provide genomic coordinates/GFF3 or independently validate exon reconstruction.

A small cross-reference table (`public_at1g01010_mapping.tsv`) records the public protein → transcript → gene identifiers; its SHA-256 is also pinned. Expected SHA-256 values are recorded in `manifest.json`. Synthetic tests separately exercise multi-exon and negative-strand reconstruction, mapping exceptions, phase, and reversible IDs.
