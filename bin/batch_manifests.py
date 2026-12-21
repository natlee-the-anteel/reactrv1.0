"""Reusable, deterministic manifests for multi-species REACTR batches.

Reference assets are keyed by assembly identity; pair results are keyed by the
ordered species pair and comparison parameters; run outputs are always namespaced.
The module intentionally does not execute biological tools or invent results.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
from pathlib import Path
from typing import Any, Mapping

SCHEMA_VERSION = "1.0.0"
_SAFE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]{0,79}$")
_ACCESSION = re.compile(r"^GC[AF]_\d+\.\d+$")


def _canonical(value: Any) -> bytes:
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")


def stable_id(prefix: str, value: Any, length: int = 16) -> str:
    """Hash canonical JSON so IDs do not depend on YAML key order or whitespace."""
    if not _SAFE_NAME.fullmatch(prefix):
        raise ValueError(f"invalid ID prefix: {prefix!r}")
    return f"{prefix}-{hashlib.sha256(_canonical(value)).hexdigest()[:length]}"


def _required_string(value: Any, field: str) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{field} must be a non-empty string")
    return value.strip()


def _load_yaml(path: str | Path) -> dict[str, Any]:
    try:
        import yaml
    except ImportError as exc:
        raise RuntimeError("PyYAML is required to read batch manifests") from exc
    with Path(path).open(encoding="utf-8") as handle:
        value = yaml.safe_load(handle)
    if not isinstance(value, dict):
        raise ValueError(f"{path}: manifest root must be a mapping")
    return value


def load_batch_manifests(
    species_path: str | Path,
    comparisons_path: str | Path,
    queries_path: str | Path,
) -> dict[str, dict[str, Any]]:
    """Load and cross-validate the three independent manifest layers."""
    return validate_batch_manifests(
        _load_yaml(species_path), _load_yaml(comparisons_path), _load_yaml(queries_path)
    )


def validate_batch_manifests(
    species_manifest: Mapping[str, Any],
    comparison_manifest: Mapping[str, Any],
    query_manifest: Mapping[str, Any],
) -> dict[str, dict[str, Any]]:
    species_rows = species_manifest.get("species")
    comparisons = comparison_manifest.get("comparisons")
    queries = query_manifest.get("queries")
    if not isinstance(species_rows, list) or not species_rows:
        raise ValueError("species manifest requires a non-empty species list")
    if not isinstance(comparisons, list) or not comparisons:
        raise ValueError("comparison manifest requires a non-empty comparisons list")
    if not isinstance(queries, list) or not queries:
        raise ValueError("query manifest requires a non-empty queries list")

    species: dict[str, dict[str, Any]] = {}
    accessions: set[str] = set()
    for row in species_rows:
        if not isinstance(row, dict):
            raise ValueError("each species entry must be a mapping")
        name = _required_string(row.get("name"), "species.name")
        accession = _required_string(row.get("assembly_accession"), f"{name}.assembly_accession")
        if not _ACCESSION.fullmatch(accession):
            raise ValueError(f"{name}: assembly_accession must be a versioned GCA_/GCF_ accession")
        if accession in accessions:
            raise ValueError(f"duplicate assembly accession: {accession}")
        accessions.add(accession)
        taxid = row.get("taxid")
        if taxid is None or not str(taxid).strip():
            raise ValueError(f"{name}: taxid is required")
        species_id = stable_id("sp", {"assembly_accession": accession})
        if species_id in species:
            raise ValueError(f"duplicate species identity: {accession}")
        species[species_id] = {
            **row, "name": name, "taxid": str(taxid),
            "assembly_accession": accession, "species_id": species_id,
        }

    comparison_ids: set[str] = set()
    normalized_comparisons: dict[str, dict[str, Any]] = {}
    for row in comparisons:
        if not isinstance(row, dict):
            raise ValueError("each comparison entry must be a mapping")
        label = _required_string(row.get("name"), "comparison.name")
        target = _required_string(row.get("target"), f"{label}.target")
        base = _required_string(row.get("base"), f"{label}.base")
        target_id = _species_ref(target, species)
        base_id = _species_ref(base, species)
        if target_id == base_id:
            raise ValueError(f"{label}: target and base must be different species")
        parameters = row.get("parameters", {})
        if not isinstance(parameters, dict):
            raise ValueError(f"{label}.parameters must be a mapping")
        identity = {
            "target_species_id": target_id,
            "base_species_id": base_id,
            "method": row.get("method", "default"),
            "parameters": parameters,
        }
        comparison_id = stable_id("cmp", identity)
        if comparison_id in comparison_ids:
            raise ValueError(f"duplicate comparison definition: {label}")
        comparison_ids.add(comparison_id)
        normalized_comparisons[comparison_id] = {
            **identity, "name": label, "comparison_id": comparison_id,
        }

    query_ids: set[str] = set()
    normalized_queries: dict[str, dict[str, Any]] = {}
    for row in queries:
        if not isinstance(row, dict):
            raise ValueError("each query entry must be a mapping")
        name = _required_string(row.get("name"), "query.name")
        fasta = _required_string(row.get("fasta"), f"{name}.fasta")
        checksum = row.get("sha256")
        if checksum is not None and not re.fullmatch(r"[0-9a-f]{64}", str(checksum)):
            raise ValueError(f"{name}.sha256 must be a lowercase SHA-256 digest")
        identity = {"name": name, "fasta": fasta, "sha256": checksum}
        query_id = stable_id("qry", identity)
        if query_id in query_ids:
            raise ValueError(f"duplicate query definition: {name}")
        query_ids.add(query_id)
        requested = row.get("comparisons", list(normalized_comparisons))
        if not isinstance(requested, list) or not requested:
            raise ValueError(f"{name}.comparisons must be a non-empty list")
        resolved = []
        for item in requested:
            match = _comparison_ref(item, normalized_comparisons)
            if match not in resolved:
                resolved.append(match)
        normalized_queries[query_id] = {
            **identity, "query_id": query_id, "comparisons": resolved,
        }

    return {
        "species": {"schema_version": SCHEMA_VERSION, "species": list(species.values())},
        "comparisons": {"schema_version": SCHEMA_VERSION, "comparisons": list(normalized_comparisons.values())},
        "queries": {"schema_version": SCHEMA_VERSION, "queries": list(normalized_queries.values())},
    }


def _species_ref(value: str, species: Mapping[str, dict[str, Any]]) -> str:
    matches = [key for key, row in species.items()
               if value in {key, row["name"], row["assembly_accession"]}]
    if len(matches) != 1:
        raise ValueError(f"unknown or ambiguous species reference: {value!r}")
    return matches[0]


def _comparison_ref(value: Any, comparisons: Mapping[str, dict[str, Any]]) -> str:
    ref = _required_string(value, "query comparison reference")
    matches = [key for key, row in comparisons.items()
               if ref in {key, row["name"]}]
    if len(matches) != 1:
        raise ValueError(f"unknown or ambiguous comparison reference: {ref!r}")
    return matches[0]


def reference_asset_dir(root: str | Path, species_id: str) -> Path:
    """Shared immutable-by-convention preparation/index namespace."""
    if not re.fullmatch(r"sp-[0-9a-f]{16}", species_id):
        raise ValueError("invalid species_id")
    return Path(root) / "references" / species_id


def comparison_cache_dir(root: str | Path, comparison_id: str) -> Path:
    """Reusable pair-level results, independent of downstream query family."""
    if not re.fullmatch(r"cmp-[0-9a-f]{16}", comparison_id):
        raise ValueError("invalid comparison_id")
    return Path(root) / "comparisons" / comparison_id


def run_output_dir(root: str | Path, run_id: str) -> Path:
    """Isolate mutable, run-specific outputs and prevent cross-run collisions."""
    if not _SAFE_NAME.fullmatch(run_id) or run_id in {".", ".."}:
        raise ValueError(f"unsafe run_id: {run_id!r}")
    return Path(root) / "runs" / run_id


def atomic_write_json(path: str | Path, payload: Mapping[str, Any]) -> None:
    """Write JSON atomically; never expose a partially written manifest."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, temporary = tempfile.mkstemp(prefix=f".{target.name}.", dir=target.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
            handle.write("\n")
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temporary, target)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


def cache_is_reusable(metadata_path: str | Path, expected_fingerprint: str) -> bool:
    """A cache hit requires a complete metadata record with an exact fingerprint."""
    path = Path(metadata_path)
    if not path.is_file():
        return False
    try:
        metadata = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeError, json.JSONDecodeError):
        return False
    if metadata.get("status") != "complete" or metadata.get("fingerprint") != expected_fingerprint:
        return False
    outputs = metadata.get("outputs")
    if not isinstance(outputs, dict) or not outputs:
        return False
    for record in outputs.values():
        if not isinstance(record, dict):
            return False
        output = Path(str(record.get("path", "")))
        if not output.is_file() or output.stat().st_size != record.get("bytes"):
            return False
        digest = hashlib.sha256(output.read_bytes()).hexdigest()
        if digest != record.get("sha256"):
            return False
    return True


def publish_cache_metadata(metadata_path: str | Path, fingerprint: str,
                           outputs: Mapping[str, str | Path]) -> dict[str, Any]:
    """Publish completion only after every declared output exists and is checksummed."""
    records = {}
    for name, value in sorted(outputs.items()):
        path = Path(value)
        if not path.is_file():
            raise FileNotFoundError(f"cache output {name!r} is missing: {path}")
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        records[name] = {"path": str(path), "sha256": digest, "bytes": path.stat().st_size}
    payload = {"schema_version": SCHEMA_VERSION, "status": "complete",
               "fingerprint": fingerprint, "outputs": records}
    atomic_write_json(metadata_path, payload)
    return payload
