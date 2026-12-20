# ============================================================================
# MODULE: 02_query_filtering.smk
# Purpose: Query filtering and BLAST analysis
# ============================================================================

rule extract_filtered_target_hits: 
    input:
        query=config["true_query"],
        db=config["target_proteome"],
    output:
        filtered=config["secondary_query"]
    params:
        db_prefix=config["target_prot_prefix"],
        tmp_blast=lambda wc: config["target_tmp"].format(query=wc.query),
        evalue_thresh=1e-10,
        min_identity=15,   # percent identity threshold
        max_hits=5,           # max hits per Arabidopsis query
    run:
        import os
        from Bio import SeqIO
        from collections import defaultdict

        os.makedirs(os.path.dirname(params.tmp_blast), exist_ok=True)

        # Build BLAST DB if needed
        if not os.path.exists(f"{params.db_prefix}.pin"):
            shell(f"makeblastdb -in {input.db} -dbtype prot -out {params.db_prefix}")

        # Run BLASTP
        shell(f"blastp -query {input.query} -db {params.db_prefix} "
              f"-out {params.tmp_blast} -outfmt 6 -evalue {params.evalue_thresh} -max_target_seqs 1000")

        # Parse and filter
        hits_by_query = defaultdict(list)
        with open(params.tmp_blast) as f:
            for line in f:
                cols = line.strip().split("\t")
                if len(cols) < 12:
                    continue
                qid, sid = cols[0], cols[1]
                identity = float(cols[2])
                evalue = float(cols[10])
                if evalue <= float(params.evalue_thresh) and identity >= float(params.min_identity):
                    hits_by_query[qid].append((sid, evalue, identity))

        # Limit to top N hits per query
        selected_ids = set()
        for qid, hit_list in hits_by_query.items():
            sorted_hits = sorted(hit_list, key=lambda x: x[1])  # sort by evalue
            for hit in sorted_hits[:params.max_hits]:
                selected_ids.add(hit[0])

        def normalize_header(header):
            if "." in header:
                base, suffix = header.rsplit(".", 1)
                if suffix.isdigit():
                    return base
            return header

        # Extract protein sequences while collapsing versioned duplicate loci
        matching_records = [
            rec for rec in SeqIO.parse(input.db, "fasta")
            if rec.id in selected_ids
        ]

        records = []
        selected_by_locus = {}
        seen_sequences = set()
        for rec in matching_records:
            locus = normalize_header(rec.id)
            seq_key = str(rec.seq).strip().upper()

            if seq_key in seen_sequences:
                continue
            seen_sequences.add(seq_key)

            existing = selected_by_locus.get(locus)
            if existing is None:
                selected_by_locus[locus] = rec
                records.append(rec)
                continue

            existing_is_versioned = existing.id != normalize_header(existing.id)
            current_is_versioned = rec.id != locus
            if existing_is_versioned and not current_is_versioned:
                for idx, existing_rec in enumerate(records):
                    if existing_rec.id == existing.id:
                        records[idx] = rec
                        break
                selected_by_locus[locus] = rec

        os.makedirs(os.path.dirname(output.filtered), exist_ok=True)
        with open(output.filtered, "w") as out_f:
            SeqIO.write(records, out_f, "fasta")

rule blastp_base:
    input:
        query=config["secondary_query"],
        db=config["base_proteome"],
    output:
        out=config["base_blast"]
    params:
        db_name=config["base_prot_prefix"]
    shell:
        """
        if [ ! -f {params.db_name}.pin ]; then
            makeblastdb -in {input.db} -dbtype prot -out {params.db_name}
        fi
        blastp -query {input.query} -db {params.db_name} -out {output.out} -outfmt 6 -evalue 1e-5 -max_target_seqs 5
        """

rule convert_query_to_tsv:
    input:
        query=config["secondary_query"],
        db=config["target_proteome"]
    output:
        out=config["target_blast"]
    params:
        db_prefix=config["target_prot_prefix"],
        evalue_thresh=1e-5,
        max_hits=5
    run:
        import os
        import sys
        from Bio import SeqIO

        sys.path.insert(0, os.path.abspath("bin"))
        from blast_tabular import validate_blast_tabular

        os.makedirs(os.path.dirname(output.out), exist_ok=True)

        # Build the target-proteome BLAST database when it is not present.
        if not os.path.exists(f"{params.db_prefix}.pin"):
            shell(
                f"makeblastdb -in {input.db} -dbtype prot "
                f"-out {params.db_prefix}"
            )

        # Search the selected target proteins against the target proteome.
        shell(
            f"blastp -query {input.query} -db {params.db_prefix} "
            f"-out {output.out} -outfmt 6 -evalue {params.evalue_thresh} "
            f"-max_target_seqs {params.max_hits}"
        )

        query_ids = {record.id for record in SeqIO.parse(input.query, "fasta")}
        subject_ids = {record.id for record in SeqIO.parse(input.db, "fasta")}
        with open(output.out) as blast_out:
            hit_count = validate_blast_tabular(blast_out, query_ids, subject_ids)
        print(f"Validated {hit_count} genuine target-proteome BLASTP hits.")

rule extract_hit_ids:
    input:
        base=config["base_blast"],
        target=config["target_blast"]
    output:
        ids=config["hit_ids"]
    run:
        hits = set()
        for infile in [input.base, input.target]:
            with open(infile) as f:
                hits.update(line.split()[1] for line in f if line.strip())
        with open(output.ids, "w") as out:
            out.write("\n".join(sorted(hits)) + "\n")

rule extract_hit_sequences:
    input:
        ids=config["hit_ids"],
        base_fasta=config["base_proteome"],
        target_fasta=config["target_proteome"]
    output:
        fasta=config["hit_seqs"]
    run:
        from Bio import SeqIO

        # Load the list of hit IDs
        with open(input.ids) as f:
            ids = set(line.strip() for line in f)

        # Ensure output directory exists
        import os
        os.makedirs(os.path.dirname(output.fasta), exist_ok=True)

        # Open output FASTA for writing
        with open(output.fasta, "w") as out:
            for db_path in [input.base_fasta, input.target_fasta]:
                for rec in SeqIO.parse(db_path, "fasta"):
                    if rec.id in ids:
                        SeqIO.write(rec, out, "fasta")

rule extract_unique_pairs_no_dup_within_species:
    input:
        blast_tsv=config["base_blast"]
    output:
        unique_pairs=config["unique_pairs"]
    run:
        seen_target = set()
        seen_base = set()
        with open(input.blast_tsv) as infile, open(output.unique_pairs, "w") as outfile:
            for line in infile:
                if line.startswith("#") or not line.strip():
                    continue
                cols = line.strip().split('\t')
                target_gene, base_gene = cols[0], cols[1]

                if target_gene not in seen_target and base_gene not in seen_base:
                    seen_target.add(target_gene)
                    seen_base.add(base_gene)
                    outfile.write(f"{target_gene}\t{base_gene}\n")
