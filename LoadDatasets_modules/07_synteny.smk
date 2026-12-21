# LoadDatasets_modules/07_synteny.smk
# Purpose: Identify syntenic blocks and classify gene duplicates

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(workflow.snakefile), "..", "bin")))
from mcscanx_config import mcscanx_option_args, validate_mcscanx_config
from mcscanx_collinearity import parse_collinearity_file

# Fail before scheduling jobs if user-supplied MCScanX options are invalid.
validate_mcscanx_config(config.get("mcscanx", {}))

rule mcscanx:
    """Run pinned MCScanX v1.0.0 with explicit, validated parameters.

    -s: minimum genes required to call a collinear block (default 5)
    -g: gap penalty (default -1)
    -m: maximum gaps allowed (default 25)
    -e: alignment significance E-value (default 1e-5)
    """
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
    """Classify genes as duplicated or singleton based on MCScanX output."""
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

rule extract_all_pairs:
    """Parse MCScanX collinearity output into gene1/gene2 TSV records."""
    input:
        collinearity=config["combo_collin"]
    output:
        pairs=config["all_pair"]
    run:
        os.makedirs(os.path.dirname(output.pairs) or ".", exist_ok=True)
        records = parse_collinearity_file(input.collinearity)
        if not records:
            raise ValueError("extract_all_pairs found ZERO gene pairs in MCScanX output")
        with open(output.pairs, "w", encoding="utf-8") as handle:
            handle.write("gene1\tgene2\n")
            for gene1, gene2, _block in records:
                handle.write(f"{gene1}\t{gene2}\n")

rule extract_wgd_pairs:
    """Parse MCScanX collinearity output with its alignment/block index."""
    input:
        collinearity=config["group_collin"]
    output:
        pairs=config["group_pairs"]
    run:
        os.makedirs(os.path.dirname(output.pairs) or ".", exist_ok=True)
        records = parse_collinearity_file(input.collinearity)
        if not records:
            raise ValueError("extract_wgd_pairs found ZERO gene pairs in MCScanX output")
        with open(output.pairs, "w", encoding="utf-8") as handle:
            for gene1, gene2, block in records:
                handle.write(f"{gene1}\t{gene2}\t{block}\n")
