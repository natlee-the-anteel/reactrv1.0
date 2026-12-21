# ============================================================================
# MODULE: 09_primers.smk
# Purpose: Primer design and primer search analysis
# ============================================================================

rule design_primers_per_domain:
    input:
        cds_fasta=lambda wildcards: config["domain_cds"].format(query=wildcards.query, domain=wildcards.domain)
    output:
        primer_file=config["primers"],
        status=config["primers"] + ".status.json"
    wildcard_constraints:
        ptype="|".join(["cloning", "validation", "qpcr"])
    params:
        product_ranges={
            "qpcr": config["thresholds"]["primers"]["qpcr_product_size"],
            "validation": config["thresholds"]["primers"]["validation_product_size"],
            "cloning": config["thresholds"]["primers"]["cloning_product_size"]
        }
    run:
        import os
        import sys
        sys.path.insert(0, "bin")
        from scientific_qc import add_design_status
        import shutil
        from Bio import SeqIO
        from subprocess import run, PIPE

        os.makedirs(os.path.dirname(output.primer_file), exist_ok=True)
        product_range = params.product_ranges[wildcards.ptype]

        seqs = list(SeqIO.parse(input.cds_fasta, "fasta"))
        if not seqs:
            print(f"Warning: no CDS sequences for domain {wildcards.domain} → primers will not be designed")
            open(output.primer_file, "w").close()
            add_design_status(output.primer_file, output.status, "primer")
            return

        # Clear file
        open(output.primer_file, 'w').close()

        for record in seqs:
            seq_id = record.id
            sequence = str(record.seq).replace("U", "T")

            primer_input = "\n".join([
                f"SEQUENCE_ID={seq_id}",
                f"SEQUENCE_TEMPLATE={sequence}",
                "PRIMER_TASK=generic",
                f"PRIMER_OPT_SIZE={config['thresholds']['primers']['optimal_size']}",
                f"PRIMER_MIN_SIZE={config['thresholds']['primers']['min_size']}",
                f"PRIMER_MAX_SIZE={config['thresholds']['primers']['max_size']}",
                f"PRIMER_MIN_TM={config['thresholds']['primers']['min_tm']}",
                f"PRIMER_OPT_TM={config['thresholds']['primers']['optimal_tm']}",
                f"PRIMER_MAX_TM={config['thresholds']['primers']['max_tm']}",
                f"PRIMER_PRODUCT_SIZE_RANGE={product_range}",
                "P3_FILE_FLAG=0",
                "PRIMER_EXPLAIN_FLAG=1",
                "="
            ]) + "\n"

            try:
                result = run("primer3_core", input=primer_input.encode(), stdout=PIPE, stderr=PIPE, check=False)
                with open(output.primer_file, "a") as out_f:
                    out_f.write(f"== {seq_id} ==\n")
                    out_f.write(result.stdout.decode() + "\n")
            except FileNotFoundError:
                print(f"Warning: primer3_core not found. Skipping primer design for {seq_id}")
                with open(output.primer_file, "a") as out_f:
                    out_f.write(f"== {seq_id} ==\n")
                    out_f.write("primer3_core not installed - primer design skipped\n")
        add_design_status(output.primer_file, output.status, "primer")

rule primers_to_primersearch:
    input:
        primer3_txt=config["primers"]
    output:
        primersearch=config["primersearch_txt"]
    params:
        valid_types=["cloning", "validation", "qpcr"]
    run:
        import re

        if wildcards.ptype not in params.valid_types:
            raise ValueError(f"Invalid primer type: {wildcards.ptype}")

        out_lines = []

        with open(input.primer3_txt) as f:
            content = f.read()

        # Split by primer blocks labeled by "== geneid =="
        blocks = re.split(r"==\s*(\S+)\s*==", content)

        for i in range(1, len(blocks), 2):
            seq_id = blocks[i].strip()
            block = blocks[i + 1]

            # Find all PRIMER_LEFT_n and PRIMER_RIGHT_n entries
            lefts = re.findall(r"PRIMER_LEFT_(\d+)_SEQUENCE=([A-Za-z]+)", block)
            rights = re.findall(r"PRIMER_RIGHT_(\d+)_SEQUENCE=([A-Za-z]+)", block)

            # Pair by shared index
            pairs = {}
            for idx, seq in lefts:
                pairs[idx] = {"left": seq}
            for idx, seq in rights:
                if idx in pairs:
                    pairs[idx]["right"] = seq

            # Write output in EMBOSS primersearch format
            for idx in sorted(pairs.keys(), key=int):
                pair = pairs[idx]
                if "left" in pair and "right" in pair:
                    line = f"{seq_id}_pair{idx} {pair['left']} {pair['right']}"
                    out_lines.append(line)

        with open(output.primersearch, "w") as out_f:
            out_f.write("\n".join(out_lines) + "\n")

rule primersearch:
    conda: "../workflow/envs/annotation.yaml"
    input:
        genome = config["target_genome"],
        primers = config["primersearch_txt"]
    output:
        report = config["primersearch_sim"]
    params:
        mismatch = config["thresholds"]["primers"]["search_max_mismatches"]
    shell:
        """
        primersearch -seqall {input.genome} \
                    -infile {input.primers} \
                    -mismatch {params.mismatch} \
                    -outfile {output.report}
        """
