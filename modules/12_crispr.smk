# ============================================================================
# MODULE: 12_crispr.smk
# Purpose: CRISPR guide RNA discovery and scoring
# ============================================================================

rule discover_and_score_grna:
    conda: "../workflow/envs/crispr.yaml"
    input:
        cds = config["domain_cds"],
        idx = config["flash_fry_index"],
        header = config["header"]
    output:
        discovery = config["gRNA_discovery"],
        scored = config["crispr"],
        status = config["crispr"] + ".status.json",
    params:
        db_prefix = config["flash_fry_index"]
    shell:
        """
        # Step A: Discover candidates in the spliced CDS sequences
        java -Xmx4g -jar preset/FlashFry.jar discover \
            --database {params.db_prefix} \
            --fasta {input.cds} \
            --output {output.discovery}

        # Step B: Score candidates (Doench for efficiency, Hsu for off-targets)
        # 'dangerous' flag checks for poly-T (terminators) and high GC content
        java -Xmx4g -jar preset/FlashFry.jar score \
            --input {output.discovery} \
            --output {output.scored} \
            --database {params.db_prefix} \
            --scoringMetrics doench2014ontarget,hsu2013,dangerous

        python -c "import json,pathlib; pathlib.Path('{output.status}').write_text(json.dumps({'schema_version':'1.0.0','design_type':'gRNA','status':'in_silico_prediction','experimentally_validated':False,'interpretation':'Computational candidates only; scoring does not establish wet-lab efficacy.'},indent=2)+'\\n')"
        """
