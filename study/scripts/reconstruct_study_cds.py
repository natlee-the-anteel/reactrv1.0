#!/usr/bin/env python3
"""Reconstruct CDS with REACTR's exact shared algorithm for archived study inputs.

This permits an auditable base-species CDS reconstruction when the completed
pipeline's final target list did not request the reusable base CDS rule output.
The target reconstruction can be compared record-for-record with the archived
CDS FASTA to prove that the same input and implementation were reproduced.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from scripts.cds_reconstruction import (  # noqa: E402
    read_fasta,
    reconstruct_cds_records,
    write_fasta,
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def compare_records(left_path: Path, right_path: Path) -> dict[str, Any]:
    left = read_fasta(left_path)
    right = read_fasta(right_path)
    left_ids, right_ids = set(left), set(right)
    shared = left_ids & right_ids
    mismatches = sorted(identifier for identifier in shared if left[identifier] != right[identifier])
    missing_from_right = sorted(left_ids - right_ids)
    missing_from_left = sorted(right_ids - left_ids)
    return {
        "identical": not (mismatches or missing_from_right or missing_from_left),
        "left_records": len(left),
        "right_records": len(right),
        "shared_record_ids": len(shared),
        "sequence_mismatches": len(mismatches),
        "missing_from_right": len(missing_from_right),
        "missing_from_left": len(missing_from_left),
        "mismatch_examples": mismatches[:25],
        "missing_from_right_examples": missing_from_right[:25],
        "missing_from_left_examples": missing_from_left[:25],
    }


def reconstruct(species: str, genome_path: Path, gff3_path: Path,
                output_path: Path, report_dir: Path,
                archived_cds_path: Path | None = None) -> dict[str, Any]:
    for path in (genome_path, gff3_path):
        if not path.is_file():
            raise FileNotFoundError(path)
    print(f"[{species}] loading archived genome FASTA: {genome_path}", flush=True)
    genome = read_fasta(genome_path)
    print(f"[{species}] loaded {len(genome):,} genomic sequence records", flush=True)
    print(f"[{species}] reconstructing CDS from {gff3_path}", flush=True)
    strand_conflicts: list[dict[str, Any]] = []
    coordinate_conflicts: list[dict[str, Any]] = []
    records = reconstruct_cds_records(
        genome,
        gff3_path,
        strand_conflicts=strand_conflicts,
        coordinate_conflicts=coordinate_conflicts,
    )
    write_fasta(records, output_path)
    print(
        f"[{species}] wrote {len(records):,} CDS records; "
        f"{len(strand_conflicts):,} strand and {len(coordinate_conflicts):,} coordinate exclusions",
        flush=True,
    )
    report_dir.mkdir(parents=True, exist_ok=True)

    conflict_paths = {
        "strand": report_dir / f"{species}_strand_conflicts.json",
        "coordinate": report_dir / f"{species}_coordinate_conflicts.json",
    }
    conflict_paths["strand"].write_text(
        json.dumps({"excluded_count": len(strand_conflicts), "excluded": strand_conflicts},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    conflict_paths["coordinate"].write_text(
        json.dumps({"excluded_count": len(coordinate_conflicts), "excluded": coordinate_conflicts},
                   indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    archived_comparison = None
    if archived_cds_path:
        if not archived_cds_path.is_file():
            raise FileNotFoundError(archived_cds_path)
        archived_comparison = compare_records(output_path, archived_cds_path)

    inputs = {
        str(path): {"bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in (genome_path, gff3_path)
    }
    if archived_cds_path:
        inputs[str(archived_cds_path)] = {
            "bytes": archived_cds_path.stat().st_size,
            "sha256": sha256(archived_cds_path),
        }

    summary = {
        "schema_version": "1.0.0",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "species": species,
        "method": "scripts.cds_reconstruction.reconstruct_cds_records (same shared algorithm as REACTR CDS extraction)",
        "reconstructed_cds_records": len(records),
        "unique_genome_records": len(genome),
        "strand_conflict_exclusions": len(strand_conflicts),
        "out_of_bounds_exclusions": len(coordinate_conflicts),
        "inputs": inputs,
        "output": {
            "path": str(output_path),
            "bytes": output_path.stat().st_size,
            "sha256": sha256(output_path),
        },
        "archived_workflow_cds_comparison": archived_comparison,
        "interpretation": (
            "Computational CDS reconstruction from the archived genome and filtered GFF3. "
            "Same-assembly reference concordance is a consistency check, not independent "
            "experimental validation or proof of biological correctness."
        ),
    }
    report_path = report_dir / f"{species}_reconstruction_summary.json"
    report_path.write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    if archived_comparison and not archived_comparison["identical"]:
        return {**summary, "exit_code": 4}
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("arabidopsis", "rice"), required=True)
    parser.add_argument("--genome", type=Path, required=True)
    parser.add_argument("--gff3", type=Path, required=True)
    parser.add_argument("--output-cds", type=Path, required=True)
    parser.add_argument("--report-dir", type=Path, required=True)
    parser.add_argument("--archived-cds", type=Path)
    args = parser.parse_args()
    result = reconstruct(
        args.species, args.genome, args.gff3, args.output_cds,
        args.report_dir, args.archived_cds,
    )
    return int(result.get("exit_code", 0))


if __name__ == "__main__":
    raise SystemExit(main())
