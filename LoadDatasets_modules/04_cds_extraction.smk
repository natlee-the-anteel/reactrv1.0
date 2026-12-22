# LoadDatasets_modules/04_cds_extraction.smk
# Purpose: Reconstruct strand-aware CDS sequences for all dataset groups and the target/base comparisons.


def _write_reconstructed_cds(genome_fasta, gff_path, output_path):
    """Shared rule adapter; the same implementation is used for every dataset."""
    import os
    import sys
    from pathlib import Path

    # Snakemake is normally invoked from the repository root. Also account for
    # standalone invocation of scripts/LoadDatasets.smk from another directory.
    candidates = [Path.cwd(), Path(workflow.basedir), Path(workflow.basedir).parent]
    for candidate in candidates:
        if (candidate / "scripts" / "cds_reconstruction.py").is_file():
            sys.path.insert(0, str(candidate))
            break
    else:
        raise RuntimeError("Could not locate scripts/cds_reconstruction.py from this workflow")

    from scripts.cds_reconstruction import read_fasta, reconstruct_cds_records, write_fasta

    genome = read_fasta(genome_fasta)
    import json
    import warnings

    conflicts = []
    coordinate_conflicts = []
    records = reconstruct_cds_records(genome, gff_path, strand_conflicts=conflicts,
                                      coordinate_conflicts=coordinate_conflicts)
    write_fasta(records, output_path)
    conflict_path = Path(str(output_path) + ".strand-conflicts.json")
    conflict_path.write_text(json.dumps({"excluded_count": len(conflicts), "excluded": conflicts},
                                 indent=2, sort_keys=True) + "\n", encoding="utf-8")
    coordinate_path = Path(str(output_path) + ".coordinate-conflicts.json")
    coordinate_path.write_text(json.dumps({"excluded_count": len(coordinate_conflicts),
                                           "excluded": coordinate_conflicts},
                                          indent=2, sort_keys=True) + "\n", encoding="utf-8")
    if coordinate_conflicts:
        warnings.warn(f"Excluded {len(coordinate_conflicts)} out-of-bounds CDS records; see {coordinate_path}",
                      RuntimeWarning)
    if conflicts:
        warnings.warn(f"Excluded {len(conflicts)} ambiguous-strand CDS records; see {conflict_path}",
                      RuntimeWarning)
    print(f"Reconstructed {len(records)} CDS records into {output_path}; "
          f"excluded {len(conflicts)} ambiguous-strand records; report: {conflict_path}")


rule extract_group_cds:
    """Create the reusable CDS FASTA for one downloaded species/group."""
    resources:
        mem_mb=config.get("resources", {}).get("cds_mem_mb", 4096),
        disk_mb=config.get("resources", {}).get("default_disk_mb", 10240),
        runtime=config.get("resources", {}).get("cds_runtime_min", 120)
    input:
        genome=config["genome_group"],
        annotation=config["annotation_group"]
    output:
        cds=config["cds_group"],
        strand_report=config["cds_group"] + ".strand-conflicts.json",
        coordinate_report=config["cds_group"] + ".coordinate-conflicts.json"
    run:
        _write_reconstructed_cds(input.genome, input.annotation, output.cds)


rule extract_all_cds:
    """Extract all target CDS records from the filtered target annotation."""
    input:
        genome_fasta=config["target_genome"],
        gff_file=config["filtered_target"]
    output:
        config["target_cds"],
        config["target_cds"] + ".strand-conflicts.json",
        config["target_cds"] + ".coordinate-conflicts.json"
    run:
        _write_reconstructed_cds(input.genome_fasta, input.gff_file, output[0])


rule extract_all_base_cds:
    """Extract all base/reference CDS records from the filtered annotation."""
    input:
        genome_fasta=config["base_genome"],
        gff_file=config["filtered_based"]
    output:
        config["base_cds"],
        config["base_cds"] + ".strand-conflicts.json",
        config["base_cds"] + ".coordinate-conflicts.json"
    run:
        _write_reconstructed_cds(input.genome_fasta, input.gff_file, output[0])
