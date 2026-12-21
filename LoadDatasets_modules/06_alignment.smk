# LoadDatasets_modules/06_alignment.smk
# Purpose: Keep within-species paralogy searches separate from cross-species orthology.

rule diamond_make_db:
    resources:
        mem_mb=config.get("resources", {}).get("diamond_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("diamond_runtime_min", 240)
    conda: "../workflow/envs/sequence.yaml"
    """Create one DIAMOND database per species-scoped, remapped proteome."""
    input:
        fasta=config["clean_faa"]
    output:
        db=config["blast_dmnd"]
    threads: 4
    shell:
        """
        mkdir -p data/blast
        diamond makedb --in {input.fasta} -d {output.db} --threads {threads}
        """

rule diamond_self_blastp:
    conda: "../workflow/envs/sequence.yaml"
    """Search each species against itself; this is the only BLAST input to its duplicate MCScanX run."""
    input:
        query=lambda wc: config["clean_faa"].format(species=wc.genome),
        db=lambda wc: config["blast_dmnd"].format(species=wc.genome)
    output:
        out=config["group_blast"]
    threads: 8
    resources:
        mem_mb=config.get("resources", {}).get("diamond_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("diamond_runtime_min", 240)
    params:
        evalue=1e-3,
        max_target_seqs=500
    shell:
        """
        mkdir -p data/mcscanx
        diamond blastp --query {input.query} --db {input.db} --out {output.out} \
            --evalue {params.evalue} --max-target-seqs {params.max_target_seqs} \
            --outfmt 6 --more-sensitive --threads {threads}
        """

rule diamond_target_vs_base:
    conda: "../workflow/envs/sequence.yaml"
    """Cross-species target-to-base similarity; never used for within-species duplication calls."""
    input:
        query=lambda wc: config["clean_faa"].format(species="target"),
        db=lambda wc: config["blast_dmnd"].format(species="base")
    output:
        out=config["target_vs_base"]
    threads: 8
    resources:
        mem_mb=config.get("resources", {}).get("diamond_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("diamond_runtime_min", 240)
    shell:
        """
        mkdir -p data/blast
        diamond blastp --query {input.query} --db {input.db} --out {output.out} \
            --evalue 1e-3 --max-target-seqs 500 --outfmt 6 --more-sensitive --threads {threads}
        """

rule diamond_base_vs_target:
    conda: "../workflow/envs/sequence.yaml"
    """Cross-species base-to-target similarity; retained in its own output namespace."""
    input:
        query=lambda wc: config["clean_faa"].format(species="base"),
        db=lambda wc: config["blast_dmnd"].format(species="target")
    output:
        out=config["base_vs_target"]
    threads: 8
    resources:
        mem_mb=config.get("resources", {}).get("diamond_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("diamond_runtime_min", 240)
    shell:
        """
        mkdir -p data/blast
        diamond blastp --query {input.query} --db {input.db} --out {output.out} \
            --evalue 1e-3 --max-target-seqs 500 --outfmt 6 --more-sensitive --threads {threads}
        """

rule combine_blast:
    conda: "../workflow/envs/sequence.yaml"
    """Combine only the two directed cross-species searches for orthology/synteny."""
    input:
        blast1=config["target_vs_base"],
        blast2=config["base_vs_target"]
    output:
        combined=config["combo_blast"]
    shell:
        """
        mkdir -p data/mcscanx
        cat {input.blast1} {input.blast2} > {output.combined}
        """
