# LoadDatasets_modules/02_gff_processing.smk
# Purpose: GFF3 filtering, format conversion, and preparation for MCScanX

rule filter_gff:
    """Filter GFF3 to keep only gene, mRNA, and CDS features."""
    input: config["annotation_group"]
    output: config["filtered_group"]
    shell:
        "awk '$3==\"gene\" || $3==\"mRNA\" || $3==\"CDS\"' {input} > {output}"

rule gff_to_bed:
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
    """Create species-scoped MCScanX coordinates and a reversible ID map."""
    input:
        gff=config["filtered_group"]
    output:
        parsed=config["scan_combo"],
        remapped=config["remapped_gff"],
        mapping=config["species_map"]
    run:
        import os
        import sys
        sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(workflow.snakefile), "bin")))
        from species_id_map import IdentifierMap, remap_gff3, protein_to_gene_map

        os.makedirs(os.path.dirname(output.parsed) or ".", exist_ok=True)
        species = wildcards.group
        id_map = IdentifierMap()
        remap_gff3(input.gff, output.remapped, species, id_map)
        protein_to_gene = protein_to_gene_map(output.remapped)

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
                protein_id = attrs.get("protein_id")
                gene_id = protein_to_gene.get(protein_id) if protein_id else None
                if not gene_id:
                    raise ValueError(
                        f"Cannot resolve CDS protein_id to a gene in {input.gff}: {protein_id!r}"
                    )
                rows.append((parts[0], gene_id, int(parts[3]), int(parts[4])))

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
