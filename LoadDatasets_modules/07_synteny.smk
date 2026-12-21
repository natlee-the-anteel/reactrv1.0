# LoadDatasets_modules/07_synteny.smk
# Purpose: Separate within-species duplication classification from cross-species synteny.

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(workflow.snakefile), "..", "bin")))
from mcscanx_config import mcscanx_option_args, validate_mcscanx_config
from mcscanx_collinearity import parse_collinearity_file
from species_id_map import IdentifierMap

validate_mcscanx_config(config.get("mcscanx", {}))

rule mcscanx_within_species:
    """Run MCScanX on one species' GFF and self-vs-self DIAMOND results."""
    input:
        gff=config["group_filtered_gff"],
        blast=config["group_blast"]
    output:
        collinearity=config["group_collin"]
    params:
        options=" ".join(mcscanx_option_args(config["mcscanx"]))
    threads: 8
    shell:
        """
        preset/MCScanX data/mcscanx/{wildcards.genome} {params.options}
        """

rule duplicate_gene_classifier:
    """Classify duplicates using only that same species' within-species MCScanX result."""
    input:
        collinearity=config["group_collin"],
        gff=config["group_filtered_gff"]
    output:
        gene_type=config["gene_type"]
    threads: 1
    shell:
        """
        preset/duplicate_gene_classifier data/mcscanx/{wildcards.genome}
        """

rule extract_wgd_pairs:
    """Export within-species collinear pairs with block provenance; never used as ortholog pairs."""
    input:
        collinearity=config["group_collin"]
    output:
        pairs=config["group_pairs"]
    run:
        os.makedirs(os.path.dirname(output.pairs) or ".", exist_ok=True)
        records = parse_collinearity_file(input.collinearity)
        with open(output.pairs, "w", encoding="utf-8") as handle:
            handle.write("gene1\tgene2\tblock\n")
            for gene1, gene2, block in records:
                handle.write(f"{gene1}\t{gene2}\t{block}\n")

rule mcscanx_cross_species:
    """Run MCScanX on merged species GFF and bidirectional target/base DIAMOND hits."""
    input:
        gff=config["combo_gff"],
        blast=config["combo_blast"]
    output:
        collinearity=config["combo_collin"]
    params:
        options=" ".join(mcscanx_option_args(config["mcscanx"]))
    threads: 8
    shell:
        """
        preset/MCScanX data/mcscanx/target_base {params.options}
        """

rule extract_all_pairs:
    """Export cross-species syntenic/orthology pairs using original FASTA IDs."""
    input:
        collinearity=config["combo_collin"],
        target_map=lambda wc: config["species_map"].format(group="target"),
        base_map=lambda wc: config["species_map"].format(group="base")
    output:
        pairs=config["all_pair"]
    run:
        os.makedirs(os.path.dirname(output.pairs) or ".", exist_ok=True)
        records = parse_collinearity_file(input.collinearity)
        target_map = IdentifierMap.read(input.target_map)
        base_map = IdentifierMap.read(input.base_map)

        def restore(identifier):
            for species, mapping in (("target", target_map), ("base", base_map)):
                try:
                    mapped_species, _kind, original = mapping.restore(identifier)
                except KeyError:
                    continue
                if mapped_species != species:
                    raise ValueError(
                        f"Identifier {identifier!r} is stored under unexpected species {mapped_species!r}"
                    )
                return original
            raise ValueError(
                f"Cross-species MCScanX identifier {identifier!r} is absent from both species maps"
            )

        with open(output.pairs, "w", encoding="utf-8") as handle:
            handle.write("gene1\tgene2\n")
            for gene1, gene2, _block in records:
                original1, original2 = restore(gene1), restore(gene2)
                # Cross-species records must contain one ID from each species.
                in_target_1 = gene1 in target_map.forward.values()
                in_target_2 = gene2 in target_map.forward.values()
                if in_target_1 == in_target_2:
                    raise ValueError(
                        f"Expected one target and one base ID in cross-species pair: {gene1}, {gene2}"
                    )
                handle.write(f"{original1}\t{original2}\n")
