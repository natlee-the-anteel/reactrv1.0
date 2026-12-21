# LoadDatasets_modules/09_indexing.smk
# Purpose: Build auxiliary indexes for downstream analyses

rule gmap_build_db:
    conda: "../workflow/envs/annotation.yaml"
    """Build GMAP index for genomic mapping of mRNA sequences.
    
    GMAP (Genomic Mapping and Alignment Program) allows fast
    mapping of cDNA/EST sequences to their genomic coordinates.
    Used in MainPipeline for annotation extraction.
    """
    input: 
        genome = config["target_genome"]
    output: 
        done = config["gmap_marker"]
    threads: 1  # gmap_build does not expose a portable worker-thread flag.
    resources:
        mem_mb=config.get("resources", {}).get("gmap_index_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("index_runtime_min", 240)
    shell:
        """
        mkdir -p data/gmap_db/target
        # Use the conda-installed gmap_build with -L flag for large genomes
        gmap_build -L -D data/gmap_db/target -d db {input.genome}
        touch {output.done}
        """

rule flashfry_index:
    conda: "../workflow/envs/crispr.yaml"
    """Build FlashFry index for CRISPR guide RNA design.
    
    FlashFry is a tool for genome-wide discovery of off-target
    matches for CRISPR-Cas9 guide RNAs. This rule creates the
    indexed database needed for fast off-target searches.
    
    Parameters:
    - enzyme: spcas9ngg (SpCas9 with NGG PAM pattern)
    """
    input:
        ref = config["target_genome"]
    output:
        idx = config["flash_fry_index"],
        header = config["header"]
    threads: 1
    resources:
        mem_mb=config.get("resources", {}).get("flashfry_mem_mb", 6144),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("flashfry_runtime_min", 120)
    params:
        heap_mb=config.get("flashfry_heap_mb", 4096)
    shell:
        """
        mkdir -p data/flashfry_tmp
        mkdir -p data/flashfry_index
        
        java -Xmx{params.heap_mb}m -jar preset/FlashFry.jar index \
            --reference {input.ref} \
            --database data/flashfry_index/genome \
            --tmpLocation data/flashfry_tmp \
            --enzyme spcas9ngg
        """
