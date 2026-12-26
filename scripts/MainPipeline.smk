# ============================================================================
# MAIN PIPELINE (Modularized)
# Purpose: Include all modular workflows and define final aggregation rule
# ============================================================================

# Include initialization module (must be first)
include: "../modules/00_init.smk"

# Include all functional modules
include: "../modules/01_setup.smk"
include: "../modules/02_query_filtering.smk"
#include: "../modules/03_deeploc2.smk"
include: "../modules/04_hmmer.smk"
include: "../modules/05_alignment_phylo.smk"
include: "../modules/06_domain_analysis.smk"
include: "../modules/07_annotation.smk"
include: "../modules/08_gmap.smk"
include: "../modules/09_primers.smk"
include: "../modules/10_conservation.smk"
include: "../modules/11_visualization.smk"
include: "../modules/12_crispr.smk"


# ============================================================================
# MAIN AGGREGATION RULE
# ============================================================================

rule gene_model_qc:
    input:
        gff=config["target_gff"],
        cds=config["target_cds"]
    output:
        report="output/gene_model_qc.json"
    run:
        import sys
        sys.path.insert(0, "bin")
        from scientific_qc import write_gene_model_qc
        write_gene_model_qc(input.gff, input.cds, output.report)

rule discover_domain_outputs:
    input:
        lambda wildcards: checkpoint_domain_outputs(wildcards)
    output:
        touch("output/{query}/.domain_analysis_done")

rule discover_pair_outputs:
    input:
        lambda wildcards: checkpoint_pair_outputs(wildcards)
    output:
        touch("output/{query}/.pair_analysis_done")

rule all:
    input:
        "output/gene_model_qc.json",
        # Setup and query generation (per query)
        expand(config["setup_marker"], query=QUERIES),
        expand(config["secondary_query"], query=QUERIES),
        expand(config["true_query"], query=QUERIES),
        #expand(config["deeploc2_results"], query=QUERIES),
        
        # BLAST outputs (per query)
        expand(config["base_blast"], query=QUERIES),
        expand(config["target_blast"], query=QUERIES),
        expand(config["unique_pairs"], query=QUERIES),
        
        # HMMER outputs (per query)
        expand(config["hmmer_scan"], query=QUERIES),
        expand(config["hmmer_done"], query=QUERIES),
        expand(config["sort_marker"], query=QUERIES),
        expand(config["sort_text"], query=QUERIES),
        
        # Dynamic checkpoints expand downstream jobs after each generator completes.
        expand("output/{query}/.domain_analysis_done", query=QUERIES),
        expand("output/{query}/.pair_analysis_done", query=QUERIES),

        # Global, species-scoped duplication analyses (independent of query families).
        expand(config["within_species_pairs"], genome=GROUPS),
        expand(config["gene_type"], genome=GROUPS),

    # This rule must be the default even though aggregation helpers are defined above it.
    default_target: True
