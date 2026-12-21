# LoadDatasets_modules/07_synteny.smk
# Purpose: Separate within-species duplication classification from cross-species synteny.

import os
import sys

from pathlib import Path
_bin_candidates = [
    Path.cwd() / "bin",
    Path(os.path.dirname(workflow.snakefile)) / ".." / "bin",
    Path(os.path.dirname(workflow.snakefile)) / "bin",
]
for _candidate in _bin_candidates:
    if (_candidate / "mcscanx_config.py").is_file():
        sys.path.insert(0, str(_candidate.resolve()))
        break
from mcscanx_config import mcscanx_option_args, validate_mcscanx_config
from mcscanx_collinearity import parse_collinearity_file
from species_id_map import IdentifierMap
from synteny_provenance import restore_cross_species_pair, selected_protein_ids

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
    threads: 1  # MCScanX v1.0.0 is single-threaded.
    resources:
        mem_mb=config.get("resources", {}).get("mcscanx_mem_mb", 4096),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("mcscanx_runtime_min", 240)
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

rule extract_within_species_pairs:
    """Export within-species collinear pairs with block provenance; not a WGD assertion."""
    input:
        collinearity=config["group_collin"]
    output:
        pairs=config["within_species_pairs"]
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
    threads: 1  # MCScanX v1.0.0 is single-threaded.
    resources:
        mem_mb=config.get("resources", {}).get("mcscanx_mem_mb", 4096),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("mcscanx_runtime_min", 240)
    shell:
        """
        preset/MCScanX data/mcscanx/target_base {params.options}
        """

rule extract_all_pairs:
    """Export cross-species syntenic/orthology pairs using original FASTA IDs."""
    input:
        collinearity=config["combo_collin"],
        target_map=lambda wc: config["species_map"].format(group="target"),
        base_map=lambda wc: config["species_map"].format(group="base"),
        target_isoform_map=lambda wc: config["isoform_map"].format(group="target"),
        base_isoform_map=lambda wc: config["isoform_map"].format(group="base")
    output:
        pairs=config["all_pair"]
    run:
        os.makedirs(os.path.dirname(output.pairs) or ".", exist_ok=True)
        records = parse_collinearity_file(input.collinearity)
        target_map = IdentifierMap.read(input.target_map)
        base_map = IdentifierMap.read(input.base_map)
        target_isoforms = selected_protein_ids(input.target_isoform_map)
        base_isoforms = selected_protein_ids(input.base_isoform_map)

        with open(output.pairs, "w", encoding="utf-8") as handle:
            handle.write("gene1\\tgene2\\n")
            for gene1, gene2, _block in records:
                original1, original2 = restore_cross_species_pair(
                    gene1, gene2, target_map, base_map,
                    target_isoforms=target_isoforms, base_isoforms=base_isoforms
                )
                handle.write(f"{original1}\\t{original2}\\n")
