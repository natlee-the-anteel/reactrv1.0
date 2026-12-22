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
    threads: 1
    resources:
        mem_mb=config.get("resources", {}).get("flashfry_mem_mb", 6144),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("flashfry_runtime_min", 120)
    params:
        db_prefix = config["flash_fry_index"],
        heap_mb = config.get("flashfry_heap_mb", 4096)
    shell:
        """
        # Step A: Discover candidates in the spliced CDS sequences
        java -Xmx{params.heap_mb}m -jar preset/FlashFry.jar discover \
            --database {params.db_prefix} \
            --fasta {input.cds} \
            --output {output.discovery}

        # Step B: Score candidates (Doench for efficiency, Hsu for off-targets)
        # 'dangerous' flag checks for poly-T (terminators) and high GC content
        java -Xmx{params.heap_mb}m -jar preset/FlashFry.jar score \
            --input {output.discovery} \
            --output {output.scored} \
            --database {params.db_prefix} \
            --scoringMetrics doench2014ontarget,hsu2013,dangerous

        python -c "import json,pathlib; pathlib.Path('{output.status}').write_text(json.dumps({{'schema_version':'1.0.0','design_type':'gRNA','status':'in_silico_prediction','experimentally_validated':False,'interpretation':'Computational candidates only; scoring does not establish wet-lab efficacy.'}},indent=2)+'\\n')"
        """
