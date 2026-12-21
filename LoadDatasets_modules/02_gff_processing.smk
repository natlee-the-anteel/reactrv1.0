# LoadDatasets_modules/02_gff_processing.smk
# Purpose: GFF3 filtering, format conversion, and preparation for MCScanX

rule filter_gff:
    conda: "../workflow/envs/sequence.yaml"
    """Keep gene, CDS, and supported RNA transcript hierarchy features."""
    input: config["annotation_group"]
    output: config["filtered_group"]
    shell:
        "awk '$3==\"gene\" || $3==\"CDS\" || tolower($3) ~ /^(mrna|transcript|ncrna|lncrna|rrna|trna|snrna|snorna|scrna|mirna|pseudogenic_transcript)$/' {input} > {output}"

rule gff_to_bed:
    conda: "../workflow/envs/sequence.yaml"
    """Convert filtered GFF3 to BED format (gene features only)."""
    input: config["filtered_group"]
    output: config["bed_group"]
    shell: r'''
        awk '$3=="gene" {{
            split($9,a,";");
            for(i in a) if(a[i] ~ /^ID=/) {{ sub(/^ID=/,"",a[i]); id=a[i]; }}
            print $1"\t"$4-1"\t"$5"\t"id"\t.\t"$7
        }}' {input} > {output}
    '''

rule parse_gff:
    resources:
        mem_mb=config.get("resources", {}).get("annotation_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("annotation_runtime_min", 240)
    """Create species-scoped MCScanX coordinates and a reversible ID map."""
    input:
        gff=config["filtered_group"],
        fasta=config["proteome_group"]
    output:
        parsed=config["scan_combo"],
        remapped=config["remapped_gff"],
        mapping=config["species_map"],
        isoform_map=config["isoform_map"]
    run:
        import os
        import sys
        sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(workflow.snakefile), "bin")))
        from Bio import SeqIO
        from species_id_map import (
            IdentifierMap,
            gff3_hierarchy,
            remap_gff3,
            protein_to_gene_map,
            protein_ids_from_gff_attributes,
            select_representative_isoforms,
            write_isoform_map,
        )

        os.makedirs(os.path.dirname(output.parsed) or ".", exist_ok=True)
        species = wildcards.group
        policy = str(config.get("isoform_policy", "preserve")).strip().lower()
        id_map = IdentifierMap()
        remap_gff3(input.gff, output.remapped, species, id_map)
        protein_to_gene = protein_to_gene_map(output.remapped)
        original_protein_to_gene, original_protein_to_transcript, _ = gff3_hierarchy(input.gff)
        fasta_records = [(rec.id, str(rec.seq)) for rec in SeqIO.parse(input.fasta, "fasta")]
        for protein_id, _ in fasta_records:
            id_map.add(species, "protein", protein_id)
        selection = select_representative_isoforms(
            fasta_records, original_protein_to_gene, policy
        )
        write_isoform_map(
            output.isoform_map,
            species,
            selection,
            id_map,
            original_protein_to_transcript,
        )

        rows = []
        with open(output.remapped, encoding="utf-8") as handle:
            for line in handle:
                if line.startswith("#"):
                    continue
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) != 9 or parts[2] != "CDS":
                    continue
                attrs = dict(
                    token.split("=", 1)
                    for token in parts[8].split(";")
                    if "=" in token
                )
                protein_ids = protein_ids_from_gff_attributes(attrs)
                if not protein_ids:
                    continue
                for protein_id in protein_ids:
                    if policy == "preserve":
                        mcscanx_id = protein_id
                    else:
                        try:
                            protein_original = id_map.restore(protein_id)[2]
                        except KeyError:
                            protein_original = protein_id
                        if protein_original not in selection.selected:
                            continue
                        mcscanx_id = protein_to_gene.get(protein_id, protein_id)
                    if not mcscanx_id:
                        raise ValueError(
                            f"Cannot resolve CDS protein_id to a gene in {input.gff}: {protein_id!r}"
                        )
                    rows.append((parts[0], mcscanx_id, int(parts[3]), int(parts[4])))

        if not rows:
            raise ValueError(f"parse_gff produced ZERO CDS-to-gene entries for {species}")

        gene_coords = {}
        for chrom, gene_id, start, end in rows:
            key = (chrom, gene_id)
            if key in gene_coords:
                gene_coords[key][0] = min(gene_coords[key][0], start)
                gene_coords[key][1] = max(gene_coords[key][1], end)
            else:
                gene_coords[key] = [start, end]

        with open(output.parsed, "w", encoding="utf-8") as handle:
            for (chrom, gene_id), (start, end) in gene_coords.items():
                handle.write(f"{chrom}\t{gene_id}\t{start}\t{end}\n")

        id_map.write(output.mapping)

rule merge_gff:
    conda: "../workflow/envs/sequence.yaml"
    """Merge target and base GFF files for combined MCScanX analysis."""
    input:
        target=config["filtered_target_gff"],
        base=config["filtered_base_gff"]
    output:
        merged=config["combo_gff"]
    shell:
        """
        mkdir -p data/mcscanx
        cat {input.target} {input.base} > {output.merged}
        """
