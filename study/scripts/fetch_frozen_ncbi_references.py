#!/usr/bin/env python3
"""Retrieve and verify only the frozen NCBI reference files needed for CDS evaluation.

The exact RefSeq accessions, file names, byte sizes, and SHA-256 values are read
from the committed study manifest. The NCBI Datasets CLI package is inspected
in-place; files are copied only after exact path, size, and checksum validation.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import zipfile
from pathlib import Path, PurePosixPath
from typing import Any

import yaml

REFERENCE_TYPES = ("cds", "protein", "rna", "gff3")
EXPECTED_ASSEMBLIES = {
    "arabidopsis": {"accession": "GCF_000001735.4", "taxid": 3702},
    "rice": {"accession": "GCF_001433935.1", "taxid": 39947},
}


def sha256_stream(stream) -> tuple[int, str]:
    digest = hashlib.sha256()
    size = 0
    for chunk in iter(lambda: stream.read(1024 * 1024), b""):
        digest.update(chunk)
        size += len(chunk)
    return size, digest.hexdigest()


def sha256_file(path: Path) -> str:
    with path.open("rb") as handle:
        return sha256_stream(handle)[1]


def load_manifest(path: Path, groups: list[str]) -> dict[str, dict[str, Any]]:
    payload = yaml.safe_load(path.read_text(encoding="utf-8"))
    assemblies = payload.get("assemblies") or []
    result: dict[str, dict[str, Any]] = {}
    for group in groups:
        matches = [row for row in assemblies if row.get("group") == group]
        if len(matches) != 1:
            raise ValueError(f"{path}: expected one {group!r} assembly entry, found {len(matches)}")
        record = matches[0]
        expected = EXPECTED_ASSEMBLIES[group]
        if record.get("accession") != expected["accession"] or record.get("taxid") != expected["taxid"]:
            raise ValueError(
                f"{group}: manifest selector mismatch; expected "
                f"{expected['accession']} / taxid {expected['taxid']}"
            )
        if record.get("verified_assembly_report", {}).get("accession") != expected["accession"]:
            raise ValueError(f"{group}: manifest lacks verified exact accession report")
        if record.get("verified_assembly_report", {}).get("taxid") != expected["taxid"]:
            raise ValueError(f"{group}: manifest lacks verified exact taxid report")
        files = record.get("required_data_files") or {}
        for kind in REFERENCE_TYPES:
            item = files.get(kind) or {}
            if not item.get("path") or int(item.get("bytes", 0)) <= 0:
                raise ValueError(f"{group}: missing/empty {kind} file entry")
            digest = str(item.get("sha256") or "")
            if len(digest) != 64 or any(c not in "0123456789abcdefABCDEF" for c in digest):
                raise ValueError(f"{group}: invalid SHA-256 for {kind}")
        if not record.get("ftp_directory_url", "").startswith("https://ftp.ncbi.nlm.nih.gov/"):
            raise ValueError(f"{group}: missing versioned NCBI FTP directory URL")
        result[group] = record
    return result


def assembly_report_from_zip(archive: zipfile.ZipFile, accession: str, taxid: int,
                             assembly_name: str) -> dict[str, Any]:
    report_names = [
        name for name in archive.namelist()
        if name.endswith("/assembly_data_report.jsonl")
    ]
    if len(report_names) != 1:
        raise ValueError(
            f"{accession}: expected exactly one assembly_data_report.jsonl in package, found {len(report_names)}"
        )
    with archive.open(report_names[0]) as handle:
        records = []
        for raw in handle:
            if not raw.strip():
                continue
            item = json.loads(raw.decode("utf-8"))
            info = item.get("assemblyInfo") or item.get("assembly_info") or {}
            organism = item.get("organism") or {}
            actual_accession = item.get("accession") or info.get("assemblyAccession") or info.get("assembly_accession")
            actual_taxid = organism.get("taxId", organism.get("taxid", organism.get("tax_id")))
            actual_name = info.get("assemblyName") or info.get("assembly_name")
            if actual_accession == accession:
                records.append({
                    "accession": actual_accession,
                    "taxid": int(actual_taxid),
                    "assembly_name": actual_name,
                    "assembly_level": info.get("assemblyLevel"),
                    "release_date": info.get("releaseDate"),
                })
    if len(records) != 1:
        raise ValueError(f"{accession}: assembly report has {len(records)} exact accession records")
    record = records[0]
    if record["taxid"] != taxid or record["assembly_name"] != assembly_name:
        raise ValueError(f"{accession}: assembly report taxid/name mismatch: {record}")
    return record


def extract_verified_reference_files(archive_path: Path, record: dict[str, Any],
                                     output_dir: Path) -> dict[str, Any]:
    group = record["group"]
    accession = record["accession"]
    result: dict[str, Any] = {}
    output_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive_path) as archive:
        report = assembly_report_from_zip(
            archive,
            accession,
            int(record["taxid"]),
            str(record["assembly_name"]),
        )
        names = archive.namelist()
        for kind in REFERENCE_TYPES:
            expected = record["required_data_files"][kind]
            filename = PurePosixPath(expected["path"]).name
            candidates = [
                name for name in names
                if PurePosixPath(name).name == filename and not name.endswith("/")
            ]
            if len(candidates) != 1:
                raise ValueError(f"{group}: expected one packaged {filename}, found {len(candidates)}")
            member = candidates[0]
            if PurePosixPath(member).parent.name != accession:
                raise ValueError(f"{group}: {member} is not inside accession directory {accession}")
            destination = output_dir / filename
            temp = destination.with_suffix(destination.suffix + ".tmp")
            try:
                with archive.open(member) as source, temp.open("wb") as sink:
                    size, digest = sha256_stream_copy(source, sink)
                if size != int(expected["bytes"]):
                    raise ValueError(f"{group} {kind}: byte count {size} != frozen {expected['bytes']}")
                if digest != expected["sha256"]:
                    raise ValueError(f"{group} {kind}: SHA-256 {digest} != frozen {expected['sha256']}")
                temp.replace(destination)
            finally:
                temp.unlink(missing_ok=True)
            result[kind] = {
                "path": str(destination),
                "archive_member": member,
                "bytes": size,
                "sha256": digest,
                "verified_against": "study/manifests/datasets.yaml",
            }
    return {"assembly_report": report, "files": result}


def sha256_stream_copy(source, sink) -> tuple[int, str]:
    digest = hashlib.sha256()
    size = 0
    while True:
        chunk = source.read(1024 * 1024)
        if not chunk:
            break
        sink.write(chunk)
        digest.update(chunk)
        size += len(chunk)
    return size, digest.hexdigest()


def fetch(groups: list[str], manifest_path: Path, datasets: str,
          output_dir: Path, keep_packages: bool = False) -> dict[str, Any]:
    records = load_manifest(manifest_path, groups)
    version = subprocess.run(
        [datasets, "version"], check=True, text=True,
        capture_output=True
    ).stdout.strip()
    frozen_manifest = yaml.safe_load(manifest_path.read_text(encoding="utf-8"))
    expected_version = str(frozen_manifest.get("datasets_cli_version") or "").strip()
    if not expected_version:
        raise ValueError(f"{manifest_path}: missing frozen datasets_cli_version")
    if version != expected_version:
        raise ValueError(
            f"NCBI Datasets CLI version mismatch: observed {version!r}, "
            f"frozen dataset retrieval used {expected_version!r}"
        )
    output_dir.mkdir(parents=True, exist_ok=True)
    package_dir = output_dir / ".packages"
    package_dir.mkdir(exist_ok=True)
    summary: dict[str, Any] = {
        "schema_version": "1.0.0",
        "datasets_cli_version": version,
        "manifest": {
            "path": str(manifest_path),
            "sha256": sha256_file(manifest_path),
        },
        "assemblies": {},
    }

    for group in groups:
        record = records[group]
        package = package_dir / f"{record['accession']}.zip"
        command = [
            datasets, "download", "genome", "accession", record["accession"],
            "--include", "gff3,rna,cds,protein",
            "--filename", str(package),
        ]
        print(
            f"[NCBI references] downloading {group} {record['accession']} "
            "CDS/protein/RNA/GFF3 package",
            flush=True,
        )
        subprocess.run(command, check=True, timeout=1800)
        if not package.is_file() or package.stat().st_size == 0:
            raise RuntimeError(f"{group}: NCBI Datasets did not produce a non-empty package")
        print(
            f"[NCBI references] verifying assembly identity, byte counts and SHA-256 for {group}",
            flush=True,
        )
        verified = extract_verified_reference_files(
            package, record, output_dir / group
        )
        print(f"[NCBI references] {group} package verified", flush=True)
        package_info = {
            "path": str(package),
            "bytes": package.stat().st_size,
            "sha256": sha256_file(package),
            "command": command,
        }
        summary["assemblies"][group] = {
            "accession": record["accession"],
            "taxid": record["taxid"],
            "assembly_name": record["assembly_name"],
            "assembly_report": verified["assembly_report"],
            "package": package_info,
            "files": verified["files"],
        }
        if not keep_packages:
            package.unlink()
    if not keep_packages:
        shutil.rmtree(package_dir, ignore_errors=True)
    report = output_dir / "ncbi-reference-inputs.json"
    report.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(summary, indent=2, sort_keys=True))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, default=Path("study/manifests/datasets.yaml"))
    parser.add_argument("--datasets", default="datasets", help="NCBI Datasets CLI v2 executable")
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--groups", nargs="+", choices=tuple(EXPECTED_ASSEMBLIES),
                        default=["arabidopsis", "rice"])
    parser.add_argument("--keep-packages", action="store_true")
    args = parser.parse_args()
    if shutil.which(args.datasets) is None:
        parser.error(f"NCBI Datasets CLI not found: {args.datasets}")
    fetch(args.groups, args.manifest, args.datasets, args.output_dir, args.keep_packages)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
