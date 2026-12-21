# Optional alignment trimming and outgroup rooting are controlled in config.yaml.

rule msa_per_domain:
    conda: "../workflow/envs/phylogeny.yaml"
    input:
        domain_fasta=config["domain_fasta"],
        split_done=config["hmmer_done"],
    output:
        aligned=config["msa_aligned"]
    threads: config["thresholds"]["iqtree"]["threads"]
    resources:
        mem_mb=config.get("resources", {}).get("iqtree_mem_mb", 8192),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("iqtree_runtime_min", 240)
    resources:
        mem_mb=config.get("resources", {}).get("alignment_mem_mb", 4096),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("alignment_runtime_min", 120)
    shell:
        """
        muscle -quiet -align {input.domain_fasta} -output {output.aligned}.tmp -threads {threads}
        awk '/^>/ {{ gsub(/-/, "_"); }} {{ print }}' {output.aligned}.tmp > {output.aligned}
        rm {output.aligned}.tmp
        """

rule iqtree_per_domain:
    input:
        aln=config["msa_aligned"]
    output:
        tree=config["tree"],
        skipped=config["tree_skip"],
        analysis_aln="output/{query}/domain_sorted/tree/{domain}/{domain}.phylo.fasta"
    log:
        config["tree_log"]
    threads: config["thresholds"]["iqtree"]["threads"]
    run:
        import os
        import subprocess
        from Bio import SeqIO
        outdir = os.path.dirname(output.tree)
        os.makedirs(outdir, exist_ok=True)
        phylo = config.get("phylogeny", {})
        if phylo.get("trimming", {}).get("enabled", False):
            subprocess.run(["trimal", "-in", input.aln, "-out", output.analysis_aln, "-automated1"], check=True)
        else:
            import shutil
            shutil.copyfile(input.aln, output.analysis_aln)
        records = list(SeqIO.parse(output.analysis_aln, "fasta"))
        outgroup = str(phylo.get("outgroup", "")).strip()
        if outgroup and outgroup not in {record.id for record in records}:
            raise ValueError(f"Configured outgroup {outgroup!r} is absent from the analysis alignment")
        kept = []
        for record in records:
            seq = str(record.seq)
            duplicate = any(
                sum(1 for a, b in zip(seq, str(old.seq)) if a == b and a != "-")
                / max(1, sum(1 for a, b in zip(seq, str(old.seq)) if a != "-" or b != "-")) >= config["thresholds"]["iqtree"]["duplicate_identity"]
                for old in kept
            )
            if not duplicate:
                kept.append(record)
        reduced = os.path.join(outdir, f"{wildcards.domain}.collapsed.fasta")
        SeqIO.write(kept, reduced, "fasta")
        unique = {str(row.seq).replace("-", "") for row in kept if str(row.seq).replace("-", "")}

        def skip(reason):
            with open(output.tree, "w") as handle:
                handle.write(f"# IQ-TREE skipped: {reason}\\n")
            with open(output.skipped, "w") as handle:
                handle.write(reason + "\\n")
            with open(log[0], "w") as handle:
                handle.write(reason + "\\n")

        if len(kept) < 2:
            skip(f"only {len(kept)} sequence(s)")
            return
        if len(unique) < 2:
            skip("all sequences identical or empty")
            return
        command = ["iqtree", "-m", "TEST", "-bb", str(config["thresholds"]["iqtree"]["ultrafast_bootstrap_replicates"]), "-nt", str(threads),
                   "-s", reduced, "-pre", os.path.join(outdir, wildcards.domain)]
        if outgroup:
            command.extend(["-o", outgroup])
        try:
            with open(log[0], "w") as handle:
                subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)
            open(output.skipped, "w").close()
        except subprocess.CalledProcessError:
            skip("IQ-TREE failed internally (uninformative alignment)")
