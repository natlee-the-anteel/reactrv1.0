#!/usr/bin/env python3
"""Freeze exact NCBI RefSeq assemblies and write auditable file provenance.

Requires NCBI Datasets CLI v2 and unzip. Large source archives and extracted
biological data are written below study/data/raw (ignored by Git); only compact
manifests/checksums should be committed.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

ASSEMBLIES = {
    "arabidopsis": {"taxid": 3702, "accession": "GCF_000001735.4", "name": "Arabidopsis thaliana", "assembly_name": "TAIR10.1"},
    "rice": {"taxid": 39947, "accession": "GCF_001433935.1", "name": "Oryza sativa subsp. japonica", "assembly_name": "IRGSP-1.0"},
}
INCLUDES = "genome,gff3,rna,cds,protein"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run_checked(command: list[str], *, cwd: Path | None = None) -> str:
    completed = subprocess.run(command, cwd=cwd, check=True, text=True,
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    return completed.stdout.strip()


def verify_report(report: Path, accession: str) -> None:
    if not report.is_file():
        raise FileNotFoundError(f"NCBI assembly report not found: {report}")
    content = report.read_text(encoding="utf-8")
    if accession not in content:
        raise ValueError(f"Downloaded package does not identify requested assembly {accession}")


def freeze_one(group: str, spec: dict[str, Any], root: Path, datasets: str) -> dict[str, Any]:
    group_dir = root / group
    group_dir.mkdir(parents=True, exist_ok=True)
    archive = group_dir / f"{spec['accession']}.zip"
    command = [datasets, "download", "genome", "accession", spec["accession"],
               "--include", INCLUDES, "--filename", str(archive)]
    run_checked(command)
    if not archive.is_file() or archive.stat().st_size == 0:
        raise RuntimeError(f"NCBI Datasets did not create a non-empty archive: {archive}")
    extracted = group_dir / "package"
    extracted.mkdir(exist_ok=True)
    run_checked(["unzip", "-o", str(archive), "-d", str(extracted)])
    report = extracted / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
    verify_report(report, spec["accession"])
    files = []
    for path in sorted(p for p in extracted.rglob("*") if p.is_file()):
        files.append({"path": str(path.relative_to(group_dir)), "bytes": path.stat().st_size,
                      "sha256": sha256_file(path)})
    if not files:
        raise RuntimeError(f"No extracted files found for {spec['accession']}")
    return {
        **spec,
        "group": group,
        "source": "NCBI Datasets",
        "source_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{spec['accession']}/",
        "download_command": command,
        "archive": {"path": str(archive.relative_to(root)), "bytes": archive.stat().st_size,
                    "sha256": sha256_file(archive)},
        "extracted_files": files,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=Path("study/data/raw"))
    parser.add_argument("--manifest", type=Path, default=Path("study/manifests/datasets.yaml"))
    parser.add_argument("--checksums", type=Path, default=Path("study/manifests/checksums.sha256"))
    parser.add_argument("--datasets", default="datasets", help="NCBI Datasets CLI executable")
    args = parser.parse_args()
    if shutil.which(args.datasets) is None:
        raise SystemExit(f"NCBI Datasets CLI not found: {args.datasets}")
    version = run_checked([args.datasets, "--version"])
    records = [freeze_one(group, spec, args.output_dir, args.datasets)
               for group, spec in ASSEMBLIES.items()]
    metadata = {
        "schema_version": "1.0.0",
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "datasets_cli_version": version,
        "datasets_cli_include": INCLUDES,
        "assemblies": records,
    }
    try:
        import yaml
    except ImportError as exc:
        raise SystemExit("PyYAML is required; install it with python -m pip install PyYAML") from exc
    args.manifest.parent.mkdir(parents=True, exist_ok=True)
    args.checksums.parent.mkdir(parents=True, exist_ok=True)
    args.manifest.write_text(yaml.safe_dump(metadata, sort_keys=False), encoding="utf-8")
    lines = []
    for record in records:
        lines.append(f"{record['archive']['sha256']}  {record['archive']['path']}")
        lines.extend(f"{item['sha256']}  {args.output_dir / record['group'] / item['path']}"
                     for item in record["extracted_files"])
    args.checksums.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({"manifest": str(args.manifest), "checksums": str(args.checksums),
                      "assemblies": [r["accession"] for r in records]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
