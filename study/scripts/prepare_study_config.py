#!/usr/bin/env python3
"""Build and preflight the pinned Arabidopsis–rice REACTR study configuration.

The OrthoDB query FASTA is a generated biological input and is intentionally
not fabricated or committed. This command turns the frozen query FASTA and
NCBI manifests into the concrete config and run manifest used by Snakemake.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

BASE_ACCESSION = "GCF_000001735.4"
TARGET_ACCESSION = "GCF_001433935.1"
BASE_TAXID = 3702
TARGET_TAXID = 39947


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def parse_query_fasta(path: Path) -> dict[str, str]:
    """Group OrthoDB representative records into REACTR's named FASTA queries."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    sequence: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(sequence)))
            header, sequence = line[1:].strip(), []
        elif header is not None:
            sequence.append(line)
        else:
            raise ValueError("Query FASTA sequence occurs before its first header")
    if header is not None:
        records.append((header, "".join(sequence)))
    if not records:
        raise ValueError(f"No FASTA records found in {path}")

    queries: dict[str, str] = {}
    for header, sequence in records:
        if not sequence or not re.fullmatch(r"[A-Za-z*]+", sequence):
            raise ValueError(f"Invalid or empty protein sequence for FASTA header {header!r}")
        # freeze_orthodb_v11.py writes >NCBI_ACCESSION|ORTHODB_GROUP_ID.
        parts = header.split("|")
        raw_id = parts[-1] if len(parts) > 1 else header.split()[0]
        query_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw_id).strip("._-")
        if not query_id:
            raise ValueError(f"Cannot derive a stable family ID from {header!r}")
        name = f"family_{query_id}"
        if name in queries:
            raise ValueError(f"Duplicate OrthoDB family identifier: {raw_id}")
        queries[name] = f">{header}\n{sequence}\n"
    if len(queries) > 20:
        raise ValueError(f"Expected at most 20 frozen families, found {len(queries)}")
    return queries


def build_config(base: dict[str, Any], queries: dict[str, str]) -> dict[str, Any]:
    """Retain repository defaults while pinning study selectors and query data."""
    config = dict(base)
    config["taxon_ids"] = {"target": TARGET_TAXID, "base": BASE_TAXID}
    config["assembly_accessions"] = {
        "target": TARGET_ACCESSION,
        "base": BASE_ACCESSION,
    }
    config["allow_taxon_discovery"] = False
    config["isoform_policy"] = base.get("isoform_policy", "preserve")
    versions = dict(base.get("database_versions") or {})
    versions["orthodb"] = "v11.0"
    config["database_versions"] = versions
    config["queries"] = queries
    return config


def command_output(command: list[str]) -> str:
    return subprocess.run(command, check=True, text=True, capture_output=True).stdout.strip()


def prepare(args: argparse.Namespace) -> dict[str, Any]:
    for required in (args.base_config, args.query_fasta, args.dataset_manifest, args.checksums):
        if not required.is_file():
            raise FileNotFoundError(f"Required frozen study input is missing: {required}")
    if args.orthodb_provenance and not args.orthodb_provenance.is_file():
        raise FileNotFoundError(f"OrthoDB provenance is missing: {args.orthodb_provenance}")

    import yaml

    base = yaml.safe_load(args.base_config.read_text(encoding="utf-8"))
    queries = parse_query_fasta(args.query_fasta)
    config = build_config(base, queries)

    # Validate with the exact repository validator used by the workflow.
    sys.path.insert(0, str(args.repo_root / "bin"))
    from config_validation import validate_user_config
    validate_user_config(config)

    args.output_config.parent.mkdir(parents=True, exist_ok=True)
    args.output_config.write_text(yaml.safe_dump(config, sort_keys=False, allow_unicode=True), encoding="utf-8")

    input_paths = [args.base_config, args.query_fasta, args.dataset_manifest, args.checksums]
    if args.orthodb_provenance:
        input_paths.append(args.orthodb_provenance)
    input_checksums = {
        str(path): {"bytes": path.stat().st_size, "sha256": sha256(path)}
        for path in input_paths
    }
    config_checksum = sha256(args.output_config)
    validation_command = [
        sys.executable, "-c",
        "import yaml,sys; from pathlib import Path; "
        "sys.path.insert(0,'bin'); from config_validation import validate_user_config; "
        "validate_user_config(yaml.safe_load(Path(sys.argv[1]).read_text()))",
        str(args.output_config),
    ]
    dry_run_command = [
        "snakemake", "-s", "workflow/Snakefile", "--dry-run", "--forceall", "--cores", "1", "all",
    ]
    manifest = {
        "schema_version": "1.0.0",
        "study": "REACTR Arabidopsis–rice fixed-assembly study",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "workflow_commit": command_output(["git", "rev-parse", "HEAD"]),
        "assemblies": {
            "base": {"species": "Arabidopsis thaliana", "taxid": BASE_TAXID, "accession": BASE_ACCESSION},
            "target": {"species": "Oryza sativa subsp. japonica", "taxid": TARGET_TAXID, "accession": TARGET_ACCESSION},
        },
        "assembly_discovery": False,
        "isoform_policy": config["isoform_policy"],
        "orthodb_release": "v11.0",
        "query_family_count": len(queries),
        "config": {"path": str(args.output_config), "sha256": config_checksum},
        "inputs": input_checksums,
        "tool_versions": {
            "python": sys.version.split()[0],
            "pyyaml": yaml.__version__,
            "snakemake": command_output(["snakemake", "--version"]),
        },
        "preflight_commands": {
            "config_validation": " ".join(validation_command),
            "snakemake_dry_run": " ".join(dry_run_command),
        },
    }
    args.output_manifest.parent.mkdir(parents=True, exist_ok=True)
    args.output_manifest.write_text(yaml.safe_dump(manifest, sort_keys=False, allow_unicode=True), encoding="utf-8")

    if args.run_dry_run:
        dry_run_env = dict(__import__("os").environ)
        dry_run_env["REACTR_CONFIG_FILE"] = str(args.output_config.resolve())
        subprocess.run(dry_run_command, check=True, env=dry_run_env)
    print(json.dumps({
        "config": str(args.output_config),
        "config_sha256": config_checksum,
        "manifest": str(args.output_manifest),
        "query_families": len(queries),
        "workflow_commit": manifest["workflow_commit"],
        "dry_run_executed": bool(args.run_dry_run),
    }, indent=2))
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    parser.add_argument("--base-config", type=Path, default=Path("config/config.yaml"))
    parser.add_argument("--query-fasta", type=Path, default=Path("study/data/processed/query_families.fasta"))
    parser.add_argument("--dataset-manifest", type=Path, default=Path("study/manifests/datasets.yaml"))
    parser.add_argument("--checksums", type=Path, default=Path("study/manifests/checksums.sha256"))
    parser.add_argument("--orthodb-provenance", type=Path, default=Path("study/data/processed/orthodb_provenance.json"))
    parser.add_argument("--output-config", type=Path, default=Path("study/config/reactr.yaml"))
    parser.add_argument("--output-manifest", type=Path, default=Path("study/manifests/run_manifest.yaml"))
    parser.add_argument("--run-dry-run", action="store_true", help="Execute Snakemake dry-run after validation")
    args = parser.parse_args()
    if not args.orthodb_provenance.exists():
        args.orthodb_provenance = None
    prepare(args)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
