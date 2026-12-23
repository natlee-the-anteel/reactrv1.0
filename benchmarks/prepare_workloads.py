#!/usr/bin/env python3
"""Generate deterministic 1/5/20-family benchmark variants from the frozen study.

Only the query-family mapping changes between generated configs. Assembly roles,
thresholds, software configuration, resource settings, and isoform policy are
inherited unchanged from study/config/reactr.yaml.
"""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import re
from pathlib import Path
from typing import Any

import yaml

WORKLOAD_SIZES = (1, 5, 20)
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


def parse_query_fasta(path: Path) -> dict[str, tuple[str, str]]:
    records: dict[str, tuple[str, str]] = {}
    header: str | None = None
    chunks: list[str] = []

    def save() -> None:
        if header is None:
            return
        parts = header.split("|")
        if len(parts) != 2:
            raise ValueError(f"{path}: expected >ACCESSION|ORTHODB_GROUP_ID header, got {header!r}")
        group_id = parts[1].split()[0]
        if group_id in records:
            raise ValueError(f"{path}: duplicate family {group_id!r}")
        sequence = "".join(chunks).replace(" ", "").upper()
        if not sequence:
            raise ValueError(f"{path}: empty query sequence for {group_id}")
        records[group_id] = (header, sequence)

    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            save()
            header, chunks = line[1:].strip(), []
        elif header is None:
            raise ValueError(f"{path}: sequence before first FASTA header")
        else:
            chunks.append(line)
    save()
    if not records:
        raise ValueError(f"{path}: no query sequences")
    return records


def query_config_entries(config: dict[str, Any]) -> dict[str, str]:
    queries = config.get("queries")
    if not isinstance(queries, dict) or not queries:
        raise ValueError("study/config/reactr.yaml must contain named query FASTA entries")
    result = {}
    for key, fasta in queries.items():
        if not isinstance(key, str) or not key.startswith("family_"):
            raise ValueError(f"Unexpected query key {key!r}; expected family_<OrthoDB group ID>")
        group_id = key[len("family_"):]
        if not re.fullmatch(r"[A-Za-z0-9_.-]+", group_id):
            raise ValueError(f"Invalid OrthoDB group ID in query key {key!r}")
        if not isinstance(fasta, str) or not fasta.strip().startswith(">"):
            raise ValueError(f"Query {key!r} is not a FASTA string")
        result[group_id] = fasta.strip() + "\n"
    return result


def _path_label(path: Path, repo_root: Path) -> str:
    try:
        return path.resolve().relative_to(repo_root.resolve()).as_posix()
    except ValueError:
        return str(path.resolve())


def validate_manifest(manifest: dict[str, Any]) -> None:
    if manifest.get("base", {}).get("assembly_accession") != BASE_ACCESSION:
        raise ValueError("Benchmark base assembly role is incorrect")
    if manifest.get("target", {}).get("assembly_accession") != TARGET_ACCESSION:
        raise ValueError("Benchmark target assembly role is incorrect")
    if manifest.get("execution", {}).get("cores") != 4:
        raise ValueError("All benchmarks must use exactly four cores")
    workloads = manifest.get("workloads") or []
    if [row.get("id") for row in workloads] != ["small", "medium", "large"]:
        raise ValueError("Benchmark workloads must be ordered small, medium, large")
    for row in workloads:
        if row.get("status") != "ready":
            raise ValueError(f"Workload {row.get('id')} is not pinned and ready")
        if row.get("cores") != 4:
            raise ValueError(f"Workload {row.get('id')} has a different core allocation")
        if row.get("target_accession") != TARGET_ACCESSION or row.get("base_accession") != BASE_ACCESSION:
            raise ValueError(f"Workload {row.get('id')} has swapped or incorrect assembly roles")
        if "config/config.yaml" in row.get("config_path", ""):
            raise ValueError(f"Workload {row.get('id')} points at the unrelated example config")
        if not row.get("family_ids") or len(row["family_ids"]) != row.get("actual_query_families"):
            raise ValueError(f"Workload {row.get('id')} has an incomplete family set")
        if len(row.get("input_checksums", {})) < 8:
            raise ValueError(f"Workload {row.get('id')} is missing input checksums")
        for path, record in row["input_checksums"].items():
            if not isinstance(record.get("bytes"), int) or record["bytes"] <= 0:
                raise ValueError(f"Workload {row.get('id')} has invalid input size for {path}")
            digest = str(record.get("sha256") or "")
            if len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
                raise ValueError(f"Workload {row.get('id')} has invalid checksum for {path}")
        command = row.get("command", [])
        if not any("study/config/reactr.yaml" in token or "{config_path}" in token for token in command):
            raise ValueError(f"Workload {row.get('id')} command does not use the generated study config")
        if "4" not in command:
            raise ValueError(f"Workload {row.get('id')} command does not pin four cores")


def prepare(repo_root: Path, output_root: Path | None = None,
            manifest_output: Path | None = None) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    source_config_path = repo_root / "study/config/reactr.yaml"
    source_query_fasta = repo_root / "study/data/processed/query_families.fasta"
    datasets_path = repo_root / "study/manifests/datasets.yaml"
    checksums_path = repo_root / "study/manifests/checksums.sha256"
    provenance_path = repo_root / "study/data/processed/orthodb_provenance.json"
    required = [source_config_path, source_query_fasta, datasets_path, checksums_path, provenance_path]
    missing = [str(path.relative_to(repo_root)) for path in required if not path.is_file()]
    if missing:
        raise FileNotFoundError("Missing pinned study inputs: " + ", ".join(missing))

    source_config = yaml.safe_load(source_config_path.read_text(encoding="utf-8"))
    if not isinstance(source_config, dict):
        raise ValueError("study/config/reactr.yaml must contain a YAML mapping")
    if source_config.get("assembly_accessions") != {
        "target": TARGET_ACCESSION, "base": BASE_ACCESSION
    }:
        raise ValueError("Pinned study config has incorrect base/target assembly roles")
    if source_config.get("taxon_ids") != {"target": TARGET_TAXID, "base": BASE_TAXID}:
        raise ValueError("Pinned study config has incorrect base/target taxonomy IDs")

    query_by_family = query_config_entries(source_config)
    fasta_by_family = parse_query_fasta(source_query_fasta)
    if set(query_by_family) != set(fasta_by_family):
        raise ValueError(
            "Query IDs differ between generated config and frozen query_families.fasta: "
            f"config-only={sorted(set(query_by_family)-set(fasta_by_family))}, "
            f"fasta-only={sorted(set(fasta_by_family)-set(query_by_family))}"
        )
    for group_id, query in query_by_family.items():
        header_and_sequence = query.splitlines()
        if not header_and_sequence or header_and_sequence[0].lstrip(">") != fasta_by_family[group_id][0]:
            raise ValueError(f"Config query header differs from frozen FASTA for {group_id}")
        sequence = "".join(line.strip() for line in header_and_sequence[1:]).upper()
        if sequence != fasta_by_family[group_id][1]:
            raise ValueError(f"Config query sequence differs from frozen FASTA for {group_id}")

    ortho_provenance = json.loads(provenance_path.read_text(encoding="utf-8"))
    frozen_outputs = ortho_provenance.get("outputs") or {}
    required_ortho_outputs = ("orthodb_gene_map.tsv", "orthodb_groups.tsv", "orthodb_reference.tsv")
    for name in required_ortho_outputs:
        expected = frozen_outputs.get(name, {}).get("sha256")
        file_path = repo_root / "study/data/processed" / name
        if not expected or not file_path.is_file() or sha256(file_path) != expected:
            raise ValueError(f"OrthoDB frozen output {name} is missing or fails its provenance SHA-256")

    if output_root is None:
        output_root = repo_root / "benchmarks/generated"
    output_root.mkdir(parents=True, exist_ok=True)

    workflow_inputs = [
        repo_root / "workflow/Snakefile",
        repo_root / "Snakefile",
        repo_root / "setup.sh",
        repo_root / "scripts/setup.sh",
        repo_root / "dev/requirements-dev.txt",
        *sorted((repo_root / "workflow/envs").glob("*.yaml")),
    ]
    absent_workflow_inputs = [str(path.relative_to(repo_root)) for path in workflow_inputs if not path.is_file()]
    if absent_workflow_inputs:
        raise FileNotFoundError("Missing workflow/environment inputs: " + ", ".join(absent_workflow_inputs))
    exact_inputs = list(dict.fromkeys([*required, *workflow_inputs]))
    inputs = {
        str(path.relative_to(repo_root)): {
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
        for path in exact_inputs
    }
    for name in required_ortho_outputs:
        path = repo_root / "study/data/processed" / name
        inputs[str(path.relative_to(repo_root))] = {
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }

    all_family_ids = sorted(query_by_family)
    workload_rows = []
    for requested in WORKLOAD_SIZES:
        selected_ids = all_family_ids[:min(requested, len(all_family_ids))]
        if not selected_ids:
            raise ValueError(f"No query families available for workload size {requested}")
        subset = copy.deepcopy(source_config)
        subset["queries"] = {
            f"family_{group_id}": query_by_family[group_id]
            for group_id in selected_ids
        }

        name = {1: "small", 5: "medium", 20: "large"}[requested]
        directory = output_root / name
        directory.mkdir(parents=True, exist_ok=True)
        config_path = directory / "reactr.yaml"
        query_path = directory / "query_families.fasta"
        config_path.write_text(
            yaml.safe_dump(subset, sort_keys=False, allow_unicode=True),
            encoding="utf-8",
        )
        query_content = "".join(
            f">{fasta_by_family[group_id][0]}\n{fasta_by_family[group_id][1]}\n"
            for group_id in selected_ids
        )
        query_path.write_text(query_content, encoding="utf-8")

        workload_inputs = dict(inputs)
        for path in (config_path, query_path):
            workload_inputs[_path_label(path, repo_root)] = {
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
        row = {
            "id": name,
            "scale": name,
            "requested_query_families": requested,
            "actual_query_families": len(selected_ids),
            "family_ids": selected_ids,
            "status": "ready",
            "reduced_workload": len(selected_ids) < requested,
            "reason": (
                f"Uses the first {len(selected_ids)} lexicographically sorted frozen OrthoDB "
                "family IDs from the 20-family pilot."
            ),
            "target_accession": TARGET_ACCESSION,
            "target_taxid": TARGET_TAXID,
            "base_accession": BASE_ACCESSION,
            "base_taxid": BASE_TAXID,
            "cores": 4,
            "config_path": _path_label(config_path, repo_root),
            "config_sha256": sha256(config_path),
            "query_fasta_path": _path_label(query_path, repo_root),
            "query_fasta_sha256": sha256(query_path),
            "query_residues": sum(len(fasta_by_family[group_id][1]) for group_id in selected_ids),
            "input_checksums": workload_inputs,
            "command": [
                "snakemake", "--snakefile", "{repo}/workflow/Snakefile",
                "--directory", "{work_dir}", "--use-conda", "--conda-frontend", "mamba",
                "--conda-prefix", "{repo}/.snakemake/conda", "--cores", "4",
                "--printshellcmds", "--configfile", "{config_path}",
                "--rerun-incomplete", "all",
            ],
        }
        workload_path = directory / "workload.json"
        workload_path.write_text(
            json.dumps(row, indent=2, sort_keys=True) + "\n",
            encoding="utf-8",
        )
        row["workload_manifest_path"] = _path_label(workload_path, repo_root)
        row["workload_manifest_sha256"] = sha256(workload_path)
        workload_rows.append(row)

    manifest = {
        "schema_version": "2.0.0",
        "description": (
            "Controlled benchmark variants of the frozen Arabidopsis-base / rice-target REACTR study. "
            "Only the nested query-family count changes; all four-core and scientific settings are shared."
        ),
        "execution": {
            "cores": 4,
            "replicates": 3,
            "runner": "ubuntu-24.04",
            "timed_interval": "Snakemake full execution only; NCBI downloads, staging, setup, config generation and dry-run excluded.",
            "cache_protocol": (
                "Preinstall the same pinned Conda environments and checkout-pinned external assets for every replicate. "
                "Pre-stage the exact base/target genome, proteome, annotation, and download provenance from the same completed full-study run."
            ),
            "sampling_interval_ms": 200,
            "memory_metric": "Sampled aggregate RSS of Snakemake process and observed descendants.",
            "disk_metric": "After-run recursive file-size scan; report workflow output and complete work directory separately.",
        },
        "base": {
            "species": "Arabidopsis thaliana",
            "taxid": BASE_TAXID,
            "assembly_accession": BASE_ACCESSION,
        },
        "target": {
            "species": "Oryza sativa subsp. japonica",
            "taxid": TARGET_TAXID,
            "assembly_accession": TARGET_ACCESSION,
        },
        "source_config": {
            "path": str(source_config_path.relative_to(repo_root)),
            "sha256": sha256(source_config_path),
        },
        "source_query_fasta": {
            "path": str(source_query_fasta.relative_to(repo_root)),
            "sha256": sha256(source_query_fasta),
        },
        "input_checksums": inputs,
        "workloads": workload_rows,
        "benchmark_results_status": "not_yet_measured",
    }
    validate_manifest(manifest)
    manifest_path = manifest_output or (repo_root / "benchmarks/workloads.json")
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return manifest


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    parser.add_argument("--output-root", type=Path)
    parser.add_argument("--manifest-output", type=Path)
    args = parser.parse_args()
    manifest = prepare(args.repo_root, args.output_root, args.manifest_output)
    print(json.dumps({
        "workloads": [
            {
                "id": item["id"],
                "actual_query_families": item["actual_query_families"],
                "family_ids": item["family_ids"],
                "config_sha256": item["config_sha256"],
                "query_fasta_sha256": item["query_fasta_sha256"],
            }
            for item in manifest["workloads"]
        ],
        "status": manifest["benchmark_results_status"],
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
