"""Per-species provenance output, generated after primary NCBI files exist."""
rule write_run_provenance:
    input:
        genome=config["genome_group"],
        proteins=config["proteome_group"],
        annotation=config["annotation_group"],
        download_record="data/genome/{group}/download_provenance.json",
    output:
        manifest="data/genome/{group}/provenance_manifest.json",
    params:
        taxid=lambda wc: config.get("taxon_ids", {}).get(wc.group),
        accession=lambda wc: config.get("assembly_accessions", {}).get(wc.group),
    run:
        import json, os, sys
        sys.path.insert(0, os.path.abspath("bin"))
        from run_provenance import write_manifest
        group = wildcards.group
        write_manifest(
            output.manifest,
            group=group,
            taxid=params.taxid,
            accession=params.accession,
            files={"genome_fasta": input.genome, "protein_fasta": input.proteins,
                   "annotation_gff3": input.annotation},
            config=config,
            database_versions=config.get("database_versions", {}),
            download_record=json.loads(open(input.download_record, encoding="utf-8").read()),
        )
