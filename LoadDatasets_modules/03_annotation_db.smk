# LoadDatasets_modules/03_annotation_db.smk
# Purpose: Build annotation databases for efficient lookup

rule build_gff_db:
    """Create gffutils SQLite database from filtered GFF3.
    
    Enables fast queries of genes, mRNA, and CDS features
    without parsing the GFF file repeatedly.
    """
    input: config["filtered_group"]
    output: config["annotation_db_group"]
    threads: 1
    resources:
        mem_mb=config.get("resources", {}).get("annotation_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("annotation_runtime_min", 240)
    run:
        import gffutils
        gff_file = input[0]
        db_file = output[0]

        if os.path.exists(db_file):
            print(f"[{wildcards.group}] GFF database already exists, skipping")
            return

        print(f"[{wildcards.group}] Building GFF database from {gff_file}...")
        try:
            db = gffutils.create_db(
                gff_file,
                db_file,
                merge_strategy="merge",
                keep_order=True,
                force=True,
                verbose=False
            )
            feature_count = db.conn.execute("SELECT COUNT(*) FROM features").fetchone()[0]
            print(f"[{wildcards.group}] Successfully built database with {feature_count} features")
        except Exception as e:
            print(f"[{wildcards.group}] Error building database: {e}")
            raise

rule samtools_index:
    threads: 1
    resources:
        mem_mb=config.get("resources", {}).get("index_mem_mb", 2048),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("index_runtime_min", 240)
    conda: "../workflow/envs/sequence.yaml"
    """Create samtools FAI index for fast random access to genome sequences."""
    input:
        config["target_genome"]
    output:
        config["genome_fna_fai"]
    shell:
        "samtools faidx {input}"
