#!/usr/bin/env python3
"""Stage exact base/target pipeline inputs from the archived successful study run.

The staged data are copied before any benchmark timer starts. The runner checks
each copy against this manifest and the archived runner's assembly selectors.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

SELECTORS = {
    "base": {"assembly_accession": "GCF_000001735.4", "taxon_id": 3702},
    "target": {"assembly_accession": "GCF_001433935.1", "taxon_id": 39947},
}
FILES = {
    "base": {
        "genome": ("work/data/genome/base/genome.fna", "data/genome/base/genome.fna"),
        "annotation": ("work/data/genome/base/annotation.gff3", "data/genome/base/annotation.gff3"),
        "download_provenance": ("work/data/genome/base/download_provenance.json", "data/genome/base/download_provenance.json"),
        "proteome": ("work/data/proteome/base/proteins.faa", "data/proteome/base/proteins.faa"),
    },
    "target": {
        "genome": ("work/data/genome/target/genome.fna", "data/genome/target/genome.fna"),
        "annotation": ("work/data/genome/target/annotation.gff3", "data/genome/target/annotation.gff3"),
        "download_provenance": ("work/data/genome/target/download_provenance.json", "data/genome/target/download_provenance.json"),
        "proteome": ("work/data/proteome/target/proteins.faa", "data/proteome/target/proteins.faa"),
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def stage(archive_root: Path, output_dir: Path) -> dict[str, Any]:
    archive_root = archive_root.resolve()
    run_manifest_path = archive_root / "run_manifest.json"
    if not run_manifest_path.is_file():
        raise FileNotFoundError(f"Missing archived runner manifest: {run_manifest_path}")
    run_manifest = json.loads(run_manifest_path.read_text(encoding="utf-8"))
    if run_manifest.get("status") != "completed" or run_manifest.get("blockers"):
        raise ValueError("Benchmark source archive is not a completed, blocker-free study run")
    if run_manifest.get("study_selectors") != SELECTORS:
        raise ValueError(f"Benchmark source run has unexpected assembly selectors: {run_manifest.get('study_selectors')}")
    stages = {item.get("name"): item.get("status") for item in run_manifest.get("stages", [])}
    if stages.get("full_two_species_workflow") != "passed":
        raise ValueError("Benchmark source run did not record a successful full two-species workflow")
    full_commands = [
        item for item in run_manifest.get("commands", [])
        if "snakemake" in item.get("command", "") and "--rerun-incomplete" in item.get("command", "")
    ]
    if len(full_commands) != 1 or full_commands[0].get("exit_code") != 0:
        raise ValueError("Benchmark source run does not contain exactly one successful full Snakemake command")

    output_dir.mkdir(parents=True, exist_ok=True)
    staged: dict[str, Any] = {}
    for group, files in FILES.items():
        for kind, (relative_source, relative_destination) in files.items():
            source = archive_root / relative_source
            if not source.is_file() or source.stat().st_size == 0:
                raise FileNotFoundError(f"Missing or empty archived {group} {kind} input: {source}")
            if kind == "download_provenance":
                provenance = json.loads(source.read_text(encoding="utf-8"))
                expected = SELECTORS[group]
                if provenance.get("requested_assembly_accession") != expected["assembly_accession"]:
                    raise ValueError(f"{group} download provenance accession does not match pinned assembly")
                if str(provenance.get("taxid")) != str(expected["taxon_id"]):
                    raise ValueError(f"{group} download provenance taxid does not match pinned assembly")
            destination = output_dir / relative_destination
            destination.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(source, destination)
            staged[f"{group}.{kind}"] = {
                "source_archive_path": relative_source,
                "staged_path": relative_destination,
                "bytes": destination.stat().st_size,
                "sha256": sha256(destination),
            }

    manifest = {
        "schema_version": "1.0.0",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "source_run": {
            "study": run_manifest.get("study"),
            "run_directory": run_manifest.get("run_directory"),
            "source_commit": run_manifest.get("repository", {}).get("commit"),
            "status": run_manifest.get("status"),
            "selectors": run_manifest.get("study_selectors"),
            "config": run_manifest.get("config"),
            "full_snakemake_command": full_commands[0],
        },
        "staging_policy": (
            "Copy the archived successful run's exact, post-download/preprocessing genome, "
            "annotation, proteome and download provenance files. They are staged before timing. "
            "Each Snakemake run then performs the same downstream filtering/indexing/analysis."
        ),
        "staged_inputs": staged,
    }
    manifest_path = output_dir / "benchmark-stage-manifest.json"
    manifest_path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    manifest["manifest_path"] = str(manifest_path)
    manifest["manifest_sha256"] = sha256(manifest_path)
    print(json.dumps(manifest, indent=2, sort_keys=True))
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive-root", type=Path, required=True,
                        help="Extracted run directory containing run_manifest.json and work/")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="Output staging directory")
    args = parser.parse_args()
    stage(args.archive_root, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
