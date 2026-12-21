"""Build deterministic, secret-safe provenance manifests for REACTR runs."""
from __future__ import annotations
import hashlib, json, os, platform, subprocess, sys
from datetime import datetime, timezone
from pathlib import Path

SCHEMA_VERSION = "1.0.0"
SECRET_MARKERS = ("TOKEN", "PASSWORD", "SECRET", "API_KEY", "PRIVATE_KEY", "CREDENTIAL")

def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()

def _safe_config(value):
    if isinstance(value, dict):
        return {str(k): ("<redacted>" if any(x in str(k).upper() for x in SECRET_MARKERS) else _safe_config(v)) for k, v in value.items()}
    if isinstance(value, list): return [_safe_config(v) for v in value]
    if isinstance(value, tuple): return [_safe_config(v) for v in value]
    if value is None or isinstance(value, (str, int, float, bool)): return value
    return str(value)

def _version(command):
    try:
        p = subprocess.run(command, check=False, capture_output=True, text=True, timeout=10)
        return (p.stdout or p.stderr).strip().splitlines()[0][:300]
    except (OSError, subprocess.SubprocessError, IndexError):
        return None

def build_manifest(*, group, taxid, accession, files, config, assembly_metadata=None,
                   database_versions=None, workflow_sha=None, generated_at=None):
    resolved = {"group": group, "taxid": str(taxid), "assembly_accession": accession}
    if assembly_metadata: resolved.update(assembly_metadata)
    checksums = {str(k): {"sha256": sha256_file(v), "bytes": Path(v).stat().st_size}
                 for k, v in sorted(files.items()) if v and Path(v).is_file()}
    return {
        "schema_version": SCHEMA_VERSION,
        "generated_at": generated_at or datetime.now(timezone.utc).isoformat(),
        "assembly": resolved,
        "inputs": checksums,
        "software": {"python": platform.python_version(), "platform": platform.platform(),
                     "snakemake": _version(["snakemake", "--version"]),
                     "ncbi_datasets": _version(["datasets", "version"])},
        "databases": database_versions or {},
        "workflow": {"git_sha": workflow_sha or _version(["git", "rev-parse", "HEAD"])},
        "configuration": _safe_config(config),
    }

def write_manifest(path, **kwargs):
    manifest = build_manifest(**kwargs)
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_suffix(target.suffix + ".tmp")
    tmp.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, target)
    return manifest
