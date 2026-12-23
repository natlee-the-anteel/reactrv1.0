# ============================================================================
# MODULE: 07_annotation.smk
# Purpose: Select target CDS records for domain-specific genomic mapping/analysis
# ============================================================================

rule extract_cds_for_domain:
    input:
        domain_fasta=config["domain_fasta"],
        cds_fasta=config["target_cds"]
    output:
        cds=config["domain_cds"]
    run:
        import os
        from Bio import SeqIO

        os.makedirs(os.path.dirname(output.cds), exist_ok=True)
        target_ids = {record.id.split()[0] for record in SeqIO.parse(input.domain_fasta, "fasta")}
        selected = [
            record for record in SeqIO.parse(input.cds_fasta, "fasta")
            if record.id.split()[0] in target_ids
        ]
        SeqIO.write(selected, output.cds, "fasta")
        print(f"[SUCCESS] Wrote {len(selected)} CDS records to {output.cds}")


rule extract_annotations_by_domain:
    input:
        gmap_gff=config["gmap_annotation"],
        gff_db=config["target_annotation"]
    output:
        gff=config["annotations"]
    run:
        import gffutils
        import os
        import sys
        import re

        target_domain = wildcards.domain
        target_protein_ids = set()

        sys.stderr.write(f"\n[STEP 1] Extracting IDs from GMAP file for: {target_domain}\n")

        # 1. Parse the GMAP GFF3 for Protein IDs
        if os.path.exists(input.gmap_gff):
            with open(input.gmap_gff, 'r') as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    # Use regex to find XP/NP IDs (e.g., XP_015624862.1)
                    matches = re.findall(r'[XN]P_\d+\.\d+', line)
                    for m in matches:
                        target_protein_ids.add(m)
        
        sys.stderr.write(f"[STEP 1] Found {len(target_protein_ids)} IDs: {list(target_protein_ids)[:3]}...\n")

        if not target_protein_ids:
            with open(output.gff, 'w') as f: f.write("##gff-version 3\n")
            return

        # 2. Database Lookup
        db = gffutils.FeatureDB(input.gff_db)
        relevant_feature_ids = set()
        
        # Iterate CDS features to find matching protein_ids
        for cds in db.features_of_type("CDS"):
            pids_in_gff = cds.attributes.get('protein_id', [])
            if any(p in target_protein_ids for p in pids_in_gff):
                relevant_feature_ids.add(cds.id)
                
                # Get the Family Tree (Parent mRNA, Grandparent Gene)
                for parent in db.parents(cds):
                    relevant_feature_ids.add(parent.id)
                    for gp in db.parents(parent):
                        relevant_feature_ids.add(gp.id)
                
                # Get Siblings (Exons)
                for parent in db.parents(cds):
                    for child in db.children(parent):
                        relevant_feature_ids.add(child.id)

        sys.stderr.write(f"[STEP 2] Matched {len(relevant_feature_ids)} features in Database.\n")

        # 3. Write Output
        os.makedirs(os.path.dirname(output.gff), exist_ok=True)
        with open(output.gff, "w") as out:
            out.write("##gff-version 3\n")
            if relevant_feature_ids:
                # Sort by chromosome and start position
                sorted_ids = sorted(relevant_feature_ids, 
                                  key=lambda x: (db[x].chrom, db[x].start))
                for fid in sorted_ids:
                    out.write(str(db[fid]) + "\n")

        sys.stderr.write(f"[STEP 3] Success! Wrote {output.gff}\n\n")

rule extract_selected_genes:
    conda: "../workflow/envs/annotation.yaml"
    input:
        gmap_gff=config["gmap_annotation"]
    output:
        txt=config["select_genes"]
    shell:
        # No GMAP hits is a valid biological outcome. awk exits successfully when
        # no Name= attributes exist, leaving a valid empty selected-gene list.
        """
        mkdir -p "$(dirname {output.txt})"
        awk -F'Name=' 'NF > 1 {{ split($2, value, ";"); print value[1] }}' {input.gmap_gff} \
            | sort -u > {output.txt}
        """

rule extract_promoters:
    input:
        genome=config["target_genome"],
        gff_db=config["target_annotation"],
        genes=config["select_genes"]
    output:
        promoters=config["promoters"]
    run:
        from Bio import SeqIO
        import gffutils
        import os
        import sys

        # Build a lightweight FASTA index; fetch only chromosomes used by
        # selected promoters instead of retaining the whole genome in RAM.
        sys.stderr.write("Opening indexed genome FASTA...\n")
        genome_index = SeqIO.index(input.genome, "fasta")
        db = None
        try:
            db = gffutils.FeatureDB(input.gff_db)

            with open(input.genes) as f:
                target_ids = {line.strip() for line in f if line.strip()}

            promoter_len = 2000
            output_records = []
            sys.stderr.write(f"Processing {len(target_ids)} genes...\n")

            # Scan the annotation database once, rather than rescanning all
            # CDS features for every requested protein identifier.
            first_cds_by_protein = {}
            for cds in db.features_of_type("CDS"):
                for protein_id in cds.attributes.get("protein_id", []):
                    if protein_id not in target_ids:
                        continue
                    current = first_cds_by_protein.get(protein_id)
                    if current is None:
                        first_cds_by_protein[protein_id] = cds
                    elif cds.strand == "+" and cds.start < current.start:
                        first_cds_by_protein[protein_id] = cds
                    elif cds.strand == "-" and cds.end > current.end:
                        first_cds_by_protein[protein_id] = cds

            for pid in sorted(target_ids):
                found_feature = first_cds_by_protein.get(pid)
                if found_feature is None:
                    sys.stderr.write(f"Warning: Could not find CDS for {pid}\n")
                    continue

                chrom = found_feature.chrom
                strand = found_feature.strand
                if chrom not in genome_index:
                    sys.stderr.write(f"Warning: Could not find chromosome {chrom} for {pid}\n")
                    continue

                if strand == "+":
                    p_start = max(1, found_feature.start - promoter_len)
                    p_end = found_feature.start - 1
                else:
                    p_start = found_feature.end + 1
                    p_end = min(len(genome_index[chrom]), found_feature.end + promoter_len)

                # FASTA index returns only the requested chromosome record.
                promo_seq = genome_index[chrom].seq[p_start - 1:p_end]
                if strand == "-":
                    promo_seq = promo_seq.reverse_complement()

                header = f">{pid}_{chrom}_{p_start}_{p_end}_{strand}"
                output_records.append(f"{header}\n{promo_seq}\n")

            os.makedirs(os.path.dirname(output.promoters) or ".", exist_ok=True)
            with open(output.promoters, "w") as f:
                f.writelines(output_records)

            sys.stderr.write(f"Done! Wrote {len(output_records)} promoters to {output.promoters}\n")
        finally:
            genome_index.close()
            if db is not None:
                db.conn.close()

rule meme_promoters:
    conda: "../workflow/envs/annotation.yaml"
    input:
        fasta=config["promoters"]
    output:
        xml=config["promoter_xml"],
        html=config["promoter_meme"],
        skipped=config["promoter_skip"]
    shell:
        """
        # Count sequences in the fasta
        seq_count=$(grep -c ">" {input.fasta} || true)

        if [ "$seq_count" -lt 2 ]; then
            echo "Too few sequences ($seq_count). Skipping MEME."
            mkdir -p $(dirname {output.xml})
            touch {output.skipped}
            # Create dummy files so Snakemake is happy
            touch {output.xml} {output.html}
        else
            meme {input.fasta} -dna -oc $(dirname {output.xml}) -mod zoops -nmotifs 10 -minw 6 -maxw 50 -revcomp
            # CRITICAL: Create the SKIPPED file as a placeholder even if we didn't skip
            touch {output.skipped}
        fi
        """
