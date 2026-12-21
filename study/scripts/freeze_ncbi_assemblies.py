#!/usr/bin/env python3
"""Freeze exact NCBI RefSeq assemblies and write auditable file provenance.

Requires NCBI Datasets CLI v2, unzip, and PyYAML. Large archives and extracted
biological files stay under study/data/raw (ignored by Git); only compact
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
INCLUDES = ("genome", "gff3", "rna", "cds", "protein")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def md5_file(path: Path) -> str:
    digest = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def display_path(path: Path) -> str:
    resolved = path.resolve()
    try:
        return resolved.relative_to(Path.cwd().resolve()).as_posix()
    except ValueError:
        return str(resolved)


def run_checked(command: list[str]) -> str:
    completed = subprocess.run(command, check=True, text=True, capture_output=True)
    return completed.stdout.strip()


def ftp_directory_url(accession: str, assembly_name: str) -> str:
    prefix, suffix = accession.split("_", 1)
    digits = suffix.split(".", 1)[0]
    if prefix not in {"GCA", "GCF"} or len(digits) != 9 or not digits.isdigit():
        raise ValueError(f"Unexpected NCBI assembly accession: {accession}")
    parts = (digits[:3], digits[3:6], digits[6:9])
    return f"https://ftp.ncbi.nlm.nih.gov/genomes/all/{prefix}/{'/'.join(parts)}/{accession}_{assembly_name}/"


def report_fields(record: dict[str, Any]) -> tuple[str | None, int | None, str | None]:
    info = record.get("assemblyInfo") or record.get("assembly_info") or {}
    organism = record.get("organism") or {}
    accession = record.get("accession") or info.get("assemblyAccession") or info.get("assembly_accession")
    taxid = organism.get("taxId", organism.get("taxid", organism.get("tax_id")))
    try:
        taxid = int(taxid)
    except (TypeError, ValueError):
        taxid = None
    name = info.get("assemblyName") or info.get("assembly_name")
    return accession, taxid, name


def verify_report(report: Path, accession: str, taxid: int | None = None,
                  assembly_name: str | None = None) -> dict[str, Any]:
    """Verify the JSONL assembly report by exact accession, taxonomy and name."""
    if not report.is_file():
        raise FileNotFoundError(f"NCBI assembly report not found: {report}")
    records = []
    for number, line in enumerate(report.read_text(encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        try:
            item = json.loads(line)
        except json.JSONDecodeError as exc:
            raise ValueError(f"Invalid assembly report JSON at line {number}") from exc
        if isinstance(item, dict):
            records.append(item)
    matches = [item for item in records if report_fields(item)[0] == accession]
    if len(matches) != 1:
        raise ValueError(f"Expected exactly one assembly report record for {accession}; found {len(matches)}")
    actual_accession, actual_taxid, actual_name = report_fields(matches[0])
    if taxid is not None and actual_taxid != taxid:
        raise ValueError(f"{accession}: expected taxid {taxid}, found {actual_taxid}")
    if assembly_name is not None and actual_name != assembly_name:
        raise ValueError(f"{accession}: expected assembly name {assembly_name!r}, found {actual_name!r}")
    info = matches[0].get("assemblyInfo") or matches[0].get("assembly_info") or {}
    return {
        "accession": actual_accession,
        "taxid": actual_taxid,
        "assembly_name": actual_name,
        "assembly_level": info.get("assemblyLevel"),
        "release_date": info.get("releaseDate"),
    }


def classify_file(path: Path) -> str | None:
    name = path.name.lower()
    # Test the more specific *_from_genomic suffixes before genomic.fna;
    # otherwise cds_from_genomic.fna and rna_from_genomic.fna are misclassified
    # as the whole-genome FASTA.
    if name.endswith("cds_from_genomic.fna") or name == "cds.fna":
        return "cds"
    if name.endswith("rna_from_genomic.fna") or name == "rna.fna":
        return "rna"
    if name.endswith(("genomic.gff", "genomic.gff3")):
        return "gff3"
    if name.endswith("genomic.fna"):
        return "genome"
    if name.endswith("protein.faa"):
        return "protein"
    return None


def required_files(paths: list[Path], accession: str) -> dict[str, Path]:
    selected: dict[str, Path] = {}
    for path in paths:
        if path.stat().st_size == 0:
            raise ValueError(f"{accession}: empty file in NCBI package: {path}")
        kind = classify_file(path)
        if kind:
            if kind in selected:
                raise ValueError(f"{accession}: duplicate {kind} file types: {selected[kind]} and {path}")
            selected[kind] = path
    missing = sorted(set(INCLUDES) - set(selected))
    if missing:
        raise ValueError(f"{accession}: NCBI package missing required file types: {missing}")
    return selected


def verify_package_md5(extracted: Path) -> dict[str, Any]:
    """Verify NCBI's own package MD5 inventory when it is provided."""
    manifest = extracted / "md5sum.txt"
    if not manifest.is_file():
        return {"present": False, "verified_files": 0}
    verified = 0
    for line in manifest.read_text(encoding="utf-8").splitlines():
        fields = line.strip().split()
        if len(fields) < 2:
            continue
        expected, relative = fields[0].lower(), fields[-1].lstrip("*")
        path = extracted / relative.removeprefix("./")
        if not path.is_file():
            raise ValueError(f"NCBI md5sum.txt refers to a missing file: {relative}")
        actual = md5_file(path)
        if actual != expected:
            raise ValueError(f"NCBI package MD5 mismatch for {relative}: {actual} != {expected}")
        verified += 1
    if verified == 0:
        raise ValueError("NCBI md5sum.txt exists but contains no verifiable files")
    return {"present": True, "verified_files": verified, "path": display_path(manifest)}


def freeze_one(group: str, spec: dict[str, Any], root: Path, datasets: str) -> dict[str, Any]:
    group_dir = root / group
    group_dir.mkdir(parents=True, exist_ok=True)
    archive = group_dir / f"{spec['accession']}.zip"
    command = [datasets, "download", "genome", "accession", spec["accession"],
               "--include", ",".join(INCLUDES), "--filename", str(archive)]
    run_checked(command)
    if not archive.is_file() or archive.stat().st_size == 0:
        raise RuntimeError(f"NCBI Datasets did not create a non-empty archive: {archive}")
    extracted = group_dir / "package"
    extracted.mkdir(exist_ok=True)
    run_checked(["unzip", "-o", str(archive), "-d", str(extracted)])

    report_path = extracted / "ncbi_dataset" / "data" / "assembly_data_report.jsonl"
    report = verify_report(report_path, spec["accession"], spec["taxid"], spec["assembly_name"])
    files = sorted(path for path in extracted.rglob("*") if path.is_file())
    selected = required_files(files, spec["accession"])
    md5 = verify_package_md5(extracted)
    extracted_records = [
        {"path": path.relative_to(group_dir).as_posix(), "bytes": path.stat().st_size,
         "sha256": sha256_file(path), "file_type": classify_file(path)}
        for path in files
    ]
    return {
        **spec,
        "group": group,
        "source": "NCBI Datasets CLI v2",
        "source_url": f"https://www.ncbi.nlm.nih.gov/datasets/genome/{spec['accession']}/",
        "ftp_directory_url": ftp_directory_url(spec["accession"], spec["assembly_name"]),
        "verified_assembly_report": report,
        "download_command": command,
        "archive": {"path": display_path(archive), "bytes": archive.stat().st_size,
                    "sha256": sha256_file(archive)},
        "ncbi_package_md5": md5,
        "required_data_files": {
            kind: {"path": display_path(path), "bytes": path.stat().st_size,
                   "sha256": sha256_file(path)}
            for kind, path in selected.items()
        },
        "extracted_files": extracted_records,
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
    if shutil.which("unzip") is None:
        raise SystemExit("unzip is required to extract the NCBI Datasets package")
    version = run_checked([args.datasets, "version"])
    records = [freeze_one(group, spec, args.output_dir, args.datasets)
               for group, spec in ASSEMBLIES.items()]
    metadata = {
        "schema_version": "1.1.0",
        "resource": "NCBI RefSeq",
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "datasets_cli_version": version,
        "datasets_cli_include": list(INCLUDES),
        "assemblies": records,
        "large_data_policy": (
            "Large archives and extracted biological files remain outside Git. "
            "Versioned NCBI assembly/FTP URLs, per-file byte sizes and SHA-256 values "
            "are recorded for retrieval and verification."
        ),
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
        for item in record["extracted_files"]:
            path = args.output_dir / record["group"] / item["path"]
            lines.append(f"{item['sha256']}  {display_path(path)}")
    args.checksums.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(json.dumps({
        "manifest": display_path(args.manifest),
        "checksums": display_path(args.checksums),
        "datasets_cli_version": version,
        "assemblies": [record["accession"] for record in records],
        "required_data_types_per_assembly": len(INCLUDES),
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
