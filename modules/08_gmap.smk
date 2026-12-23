# ============================================================================
# MODULE: 08_gmap.smk
# Purpose: GMAP genomic mapping of CDS DNA to genes
# ============================================================================

rule gmap_per_domain:
    conda: "../workflow/envs/annotation.yaml"
    input:
        cds=config["domain_cds"],
        # Require the target GMAP index before mapping any domain CDS sequences.
        gmap_index=config["gmap_marker"]
    output:
        gff=config["gmap_annotation"]
    threads: 4
    resources:
        mem_mb=config.get("resources", {}).get("gmap_mem_mb", 4096),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("gmap_runtime_min", 120)
    params:
        db_dir=config["target_gmap"],
        db_name="db"
    shell:
        """
        mkdir -p $(dirname {output.gff})

        # Check if the input file has data (-s means file exists and size > 0)
        if [ -s {input.cds} ]; then
            # We call 'gmap' directly now, relying on the Conda environment
            gmap -D {params.db_dir} -d {params.db_name} \
                 -f gff3_match_cdna -n 0 -t {threads} {input.cds} > {output.gff}
        else
            # Create a dummy/empty GFF if there are no inputs to prevent errors
            echo "## No CDS sequences to map for domain" > {output.gff}
        fi
        """
