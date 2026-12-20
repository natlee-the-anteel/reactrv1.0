# LoadDatasets_modules/04_cds_extraction.smk
# Purpose: Extract target and base CDS sequences using the shared GFF3-aware helper

rule extract_all_cds:
    """Extract spliced CDS sequences from the target genome and GFF3."""
    input:
        genome_fasta=config["target_genome"],
        gff_file=config["filtered_target"]
    output:
        config["target_cds"]
    run:
        from scripts.cds_reconstruction import (
            read_fasta_sequences,
            reconstruct_cds_sequences,
            write_cds_fasta,
        )

        genome = read_fasta_sequences(input.genome_fasta)
        records = reconstruct_cds_sequences(genome, input.gff_file)
        write_cds_fasta(records, output[0])
        print(f"Reconstructed {len(records)} target CDS records into {output[0]}")


rule extract_all_base_cds:
    """Extract spliced CDS sequences from the base/reference genome and GFF3."""
    input:
        genome_fasta=config["base_genome"],
        gff_file=config["filtered_based"]
    output:
        config["base_cds"]
    run:
        from scripts.cds_reconstruction import (
            read_fasta_sequences,
            reconstruct_cds_sequences,
            write_cds_fasta,
        )

        genome = read_fasta_sequences(input.genome_fasta)
        records = reconstruct_cds_sequences(genome, input.gff_file)
        write_cds_fasta(records, output[0])
        print(f"Reconstructed {len(records)} base CDS records into {output[0]}")
