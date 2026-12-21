# LoadDatasets_modules/05_proteome_prep.smk
# Purpose: Prepare proteome sequences and databases for analysis

rule make_proteome_db:
    """Create BLAST protein database from proteome FASTA."""
    input: config["proteome_group"]
    output: config["protein_db_group"]
    threads: 4
    shell:
        """
        makeblastdb -in {input} -dbtype prot -out data/proteome/{wildcards.group}/proteins
        touch {output}
        """

rule clean_fasta:
    """Map each protein sequence to its species-scoped gene ID for MCScanX."""
    input:
        fasta=lambda wc: f"data/proteome/{wc.group}/proteins.faa",
        gff=lambda wc: f"data/genome/{wc.group}/annotation.filtered.gff3",
        mapping=config["species_map"]
    output:
        clean="data/mcscanx/{group}.clean.faa"
    run:
        import os
        import sys
        from Bio import SeqIO
        sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(workflow.snakefile), "bin")))
        from species_id_map import IdentifierMap, mapped_id, protein_to_gene_map

        os.makedirs(os.path.dirname(output.clean), exist_ok=True)
        species = wildcards.group
        id_map = IdentifierMap.read(input.mapping)
        protein_to_gene = protein_to_gene_map(input.gff)

        written = 0
        seen = set()
        with open(output.clean, "w", encoding="utf-8") as out_f:
            for rec in SeqIO.parse(input.fasta, "fasta"):
                gene_id = protein_to_gene.get(rec.id)
                if gene_id:
                    new_id = id_map.get(species, "gene", gene_id)
                else:
                    new_id = id_map.get(species, "protein", rec.id)
                if new_id in seen:
                    raise ValueError(
                        f"[{species}] duplicate mapped FASTA identifier: {new_id}"
                    )
                seen.add(new_id)
                rec.id = new_id
                rec.description = ""
                SeqIO.write(rec, out_f, "fasta")
                written += 1

        if written == 0:
            raise ValueError(f"[{species}] clean_fasta produced ZERO sequences")
