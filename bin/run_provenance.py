"""Build deterministic, secret-safe provenance manifests for REACTR runs."""
from __future__ import annotations

import hashlib
import json
import os
import platform
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

SCHEMA_VERSION = "1.0.0"
SECRET_MARKERS = (
    "TOKEN", "PASSWORD", "SECRET", "API_KEY", "PRIVATE_KEY", "CREDENTIAL",
    "AUTHORIZATION", "ACCESS_KEY", "CLIENT_SECRET",
)


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _safe_config(value: Any) -> Any:
    if isinstance(value, dict):
        return {
            str(key): (
                "<redacted>"
                if any(marker in str(key).upper() for marker in SECRET_MARKERS)
                else _safe_config(item)
            )
            for key, item in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [_safe_config(item) for item in value]
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def _version(command: list[str]) -> str | None:
    try:
        result = subprocess.run(
            command, check=False, capture_output=True, text=True, timeout=10
        )
        output = (result.stdout or result.stderr).strip()
        return output.splitlines()[0][:300] if output else None
    except (OSError, subprocess.SubprocessError, IndexError):
        return None


def _assembly_accessions(value: Any) -> list[str]:
    found: set[str] = set()

    def visit(item: Any) -> None:
        if isinstance(item, dict):
            for key, child in item.items():
                if isinstance(child, str) and (
                    key.lower() in {"accession", "assembly_accession"}
                ) and child.startswith(("GCA_", "GCF_")):
                    found.add(child)
                else:
                    visit(child)
        elif isinstance(item, list):
            for child in item:
                visit(child)

    visit(value)
    return sorted(found)


def write_download_record(
    path: str | Path,
    *,
    bundle_path: str | Path,
    extracted_dir: str | Path,
    requested_accession: str | None,
    taxid: str | int,
    download_started_at: str,
    download_completed_at: str,
) -> dict[str, Any]:
    """Persist checksums and NCBI assembly metadata before the bundle is cleaned up."""
    bundle = Path(bundle_path)
    root = Path(extracted_dir)
    assets: dict[str, dict[str, Any]] = {}
    reports: list[Path] = []
    for asset in sorted(root.rglob("*")):
        if not asset.is_file() or asset.resolve() == bundle.resolve():
            continue
        relative = asset.relative_to(root).as_posix()
        assets[relative] = {
            "sha256": sha256_file(asset),
            "bytes": asset.stat().st_size,
        }
        if asset.name == "data_report.json":
            reports.append(asset)

    report_data: Any = None
    for report in reports:
        try:
            report_data = json.loads(report.read_text(encoding="utf-8"))
            break
        except (OSError, UnicodeError, json.JSONDecodeError):
            continue

    accessions = _assembly_accessions(report_data)
    if requested_accession:
        if accessions and requested_accession not in accessions:
            raise ValueError(
                "NCBI data_report.json assembly accession does not match the "
                f"requested accession {requested_accession!r}: {accessions!r}"
            )
        resolved_accession = requested_accession
    else:
        if len(accessions) != 1:
            raise ValueError(
                "Taxon-based assembly discovery must resolve exactly one assembly; "
                f"NCBI reported {len(accessions)} accessions: {accessions!r}. "
                "Set an explicit assembly_accessions entry."
            )
        resolved_accession = accessions[0]
    record = {
        "download_started_at": download_started_at,
        "download_completed_at": download_completed_at,
        "requested_assembly_accession": requested_accession,
        "resolved_assembly_accession": resolved_accession,
        "resolved_assembly_accessions_in_report": accessions,
        "taxid": str(taxid),
        "bundle": {
            "filename": bundle.name,
            "sha256": sha256_file(bundle),
            "bytes": bundle.stat().st_size,
        },
        "assets": assets,
        "ncbi_data_report": _safe_config(report_data) if report_data is not None else None,
    }
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.write_text(
        json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    os.replace(temporary, target)
    return record


def build_manifest(
    *,
    group: str,
    taxid: str | int,
    accession: str | None,
    files: dict[str, str | Path],
    config: dict[str, Any],
    assembly_metadata: dict[str, Any] | None = None,
    database_versions: dict[str, Any] | None = None,
    workflow_sha: str | None = None,
    generated_at: str | None = None,
    download_record: dict[str, Any] | None = None,
) -> dict[str, Any]:
    resolved = {
        "group": group,
        "taxid": str(taxid),
        "assembly_accession": accession,
    }
    if assembly_metadata:
        resolved.update(assembly_metadata)
    if download_record:
        resolved["resolved_assembly_accession"] = download_record.get(
            "resolved_assembly_accession"
        )
        resolved["resolved_assembly_accessions_in_report"] = download_record.get(
            "resolved_assembly_accessions_in_report", []
        )

    checksums = {
        str(key): {"sha256": sha256_file(path), "bytes": Path(path).stat().st_size}
        for key, path in sorted(files.items())
        if path and Path(path).is_file()
    }
    return {
        "schema_version": SCHEMA_VERSION,
        "generated_at": generated_at or utc_now(),
        "assembly": resolved,
        "inputs": checksums,
        "download": download_record or {},
        "software": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "snakemake": _version(["snakemake", "--version"]),
            "ncbi_datasets": _version(["datasets", "version"]),
        },
        "databases": _safe_config(database_versions or {}),
        "workflow": {
            "git_sha": workflow_sha or _version(["git", "rev-parse", "HEAD"])
        },
        "configuration": _safe_config(config),
    }


def write_manifest(path: str | Path, **kwargs: Any) -> dict[str, Any]:
    manifest = build_manifest(**kwargs)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_suffix(target.suffix + ".tmp")
    temporary.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    os.replace(temporary, target)
    return manifest
