#!/usr/bin/env python3
"""Run one controlled four-core REACTR benchmark replicate with resource sampling."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import psutil

BASE_ACCESSION = "GCF_000001735.4"
TARGET_ACCESSION = "GCF_001433935.1"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def file_inventory(root: Path) -> dict[str, Any]:
    count = 0
    size = 0
    for path in root.rglob("*"):
        if path.is_file() and not path.is_symlink():
            try:
                size += path.stat().st_size
                count += 1
            except OSError:
                continue
    return {"files": count, "bytes": size}


def command_version(command: list[str]) -> str | None:
    try:
        result = subprocess.run(command, check=False, capture_output=True, text=True, timeout=20)
        text = (result.stdout or result.stderr).strip()
        return text.splitlines()[0][:500] if text else None
    except (OSError, subprocess.SubprocessError):
        return None


def host_metadata() -> dict[str, Any]:
    try:
        memory_total = psutil.virtual_memory().total
    except Exception:
        memory_total = None
    try:
        cpu_model = next(
            (line.split(":", 1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
             if line.lower().startswith("model name")),
            None,
        )
    except OSError:
        cpu_model = None
    return {
        "platform": platform.platform(),
        "kernel": platform.release(),
        "machine": platform.machine(),
        "cpu_model": cpu_model,
        "logical_cpu_count": os.cpu_count(),
        "memory_total_bytes": memory_total,
        "python": platform.python_version(),
        "snakemake": command_version(["snakemake", "--version"]),
        "datasets": command_version(["datasets", "version"]),
        "blastp": command_version(["blastp", "-version"]),
    }


def validate_stage(staged_data: Path, stage_manifest_path: Path) -> dict[str, Any]:
    manifest = json.loads(stage_manifest_path.read_text(encoding="utf-8"))
    for key, record in (manifest.get("staged_inputs") or {}).items():
        path = staged_data / record["staged_path"]
        if not path.is_file() or path.stat().st_size != record["bytes"] or sha256(path) != record["sha256"]:
            raise ValueError(f"Staged input checksum verification failed: {key} ({path})")
    return manifest


def sample_process_tree(process: subprocess.Popen, interval_seconds: float) -> tuple[float, float, int]:
    """Sample aggregate RSS and cumulative CPU time until the Snakemake parent exits.

    Process sampling is intentionally approximate: children that start and exit
    between 200-ms samples can be missed, and the final RSS sample is not a
    guaranteed peak for short-lived processes.
    """
    root = psutil.Process(process.pid)
    peak_rss = 0
    cpu_by_process: dict[tuple[int, float], float] = {}
    samples = 0

    while True:
        try:
            processes = [root, *root.children(recursive=True)]
        except (psutil.NoSuchProcess, psutil.AccessDenied):
            processes = []

        current_rss = 0
        for proc in processes:
            try:
                key = (proc.pid, proc.create_time())
                times = proc.cpu_times()
                cpu_by_process[key] = max(
                    cpu_by_process.get(key, 0.0),
                    float(times.user + times.system),
                )
                current_rss += proc.memory_info().rss
            except (psutil.NoSuchProcess, psutil.AccessDenied, ProcessLookupError):
                continue
        peak_rss = max(peak_rss, current_rss)
        samples += 1

        if process.poll() is not None:
            break
        time.sleep(interval_seconds)

    return peak_rss / (1024 * 1024), sum(cpu_by_process.values()), samples


def step_counts(log_paths: list[Path]) -> dict[str, int | None]:
    pattern = re.compile(r"(\d+)\s+of\s+(\d+)\s+steps", re.IGNORECASE)
    completed = None
    total = None
    for path in log_paths:
        if not path.is_file():
            continue
        for match in pattern.finditer(path.read_text(encoding="utf-8", errors="replace")):
            done, all_steps = int(match.group(1)), int(match.group(2))
            if total is None or all_steps >= total:
                total = all_steps
                completed = done
    return {"completed_steps": completed, "scheduled_steps": total}


def run(args: argparse.Namespace) -> dict[str, Any]:
    repo_root = args.repo_root.resolve()
    workload_path = args.workload_manifest.resolve()
    config_path = args.config_path.resolve()
    staged_data = args.staged_data.resolve()
    stage_manifest_path = args.stage_manifest.resolve()
    output_dir = args.output_dir.resolve()
    work_dir = args.work_dir.resolve()
    workload = json.loads(workload_path.read_text(encoding="utf-8"))

    if workload.get("status") != "ready":
        raise ValueError("Workload manifest is not marked ready")
    if workload.get("cores") != 4:
        raise ValueError("Benchmark replicate must use exactly four cores")
    if workload.get("base_accession") != BASE_ACCESSION or workload.get("target_accession") != TARGET_ACCESSION:
        raise ValueError("Benchmark workload has incorrect/swapped base-target selectors")
    if workload.get("config_sha256") != sha256(config_path):
        raise ValueError("Generated config SHA-256 differs from workload manifest")
    import yaml
    config = yaml.safe_load(config_path.read_text(encoding="utf-8"))
    if config.get("assembly_accessions") != {
        "target": TARGET_ACCESSION, "base": BASE_ACCESSION
    }:
        raise ValueError("Generated config has incorrect base/target assembly roles")
    expected_query_keys = [f"family_{family}" for family in workload["family_ids"]]
    if list(config.get("queries", {})) != expected_query_keys:
        raise ValueError("Generated config query-family keys differ from the workload manifest")
    verified_workload_inputs = {}
    for label, expected in workload.get("input_checksums", {}).items():
        candidate = Path(label)
        source = candidate if candidate.is_absolute() else repo_root / candidate
        if not source.is_file():
            raise FileNotFoundError(f"Frozen workload input is missing: {label}")
        actual = {"bytes": source.stat().st_size, "sha256": sha256(source)}
        if actual != {"bytes": expected.get("bytes"), "sha256": expected.get("sha256")}:
            raise ValueError(f"Frozen workload input checksum/size mismatch: {label}")
        verified_workload_inputs[label] = actual
    query_path = config_path.parent / "query_families.fasta"
    if not query_path.is_file() or workload.get("query_fasta_sha256") != sha256(query_path):
        raise ValueError("Generated query FASTA SHA-256 differs from workload manifest")
    if len(workload.get("family_ids", [])) != workload.get("actual_query_families"):
        raise ValueError("Workload family IDs do not match declared query count")

    staged_manifest = validate_stage(staged_data, stage_manifest_path)
    expected_source = staged_manifest.get("source_run", {}).get("selectors", {})
    if expected_source.get("base", {}).get("assembly_accession") != BASE_ACCESSION:
        raise ValueError("Staged source base assembly is not the pinned Arabidopsis accession")
    if expected_source.get("target", {}).get("assembly_accession") != TARGET_ACCESSION:
        raise ValueError("Staged source target assembly is not the pinned rice accession")

    if work_dir.exists():
        shutil.rmtree(work_dir)
    work_dir.mkdir(parents=True)
    shutil.copytree(staged_data / "data", work_dir / "data")
    asset_link = work_dir / "preset"
    if asset_link.exists() or asset_link.is_symlink():
        asset_link.unlink()
    asset_link.symlink_to(repo_root / "preset", target_is_directory=True)

    output_dir.mkdir(parents=True, exist_ok=True)
    (output_dir / "workload.json").write_bytes(workload_path.read_bytes())
    (output_dir / "reactr-config.yaml").write_bytes(config_path.read_bytes())
    (output_dir / "query_families.fasta").write_bytes(query_path.read_bytes())
    (output_dir / "benchmark-stage-manifest.json").write_bytes(stage_manifest_path.read_bytes())

    stage_inputs = {
        "workload_inputs": verified_workload_inputs,
        **{
            key: {
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for key, path in (
                ("study/config/reactr.yaml", repo_root / "study/config/reactr.yaml"),
                ("study/manifests/datasets.yaml", repo_root / "study/manifests/datasets.yaml"),
                ("study/manifests/checksums.sha256", repo_root / "study/manifests/checksums.sha256"),
                ("study/data/processed/query_families.fasta", repo_root / "study/data/processed/query_families.fasta"),
                ("study/data/processed/orthodb_provenance.json", repo_root / "study/data/processed/orthodb_provenance.json"),
                ("workflow/Snakefile", repo_root / "workflow/Snakefile"),
            )
        },
    }
    stage_inputs["generated_config"] = {
        "bytes": config_path.stat().st_size, "sha256": sha256(config_path)
    }
    stage_inputs["generated_query_fasta"] = {
        "bytes": query_path.stat().st_size, "sha256": sha256(query_path)
    }

    env = os.environ.copy()
    env["REACTR_CONFIG_FILE"] = str(config_path)
    env["PYTHONUNBUFFERED"] = "1"

    command = [
        "snakemake",
        "--snakefile", str(repo_root / "workflow/Snakefile"),
        "--directory", str(work_dir),
        "--use-conda",
        "--conda-frontend", "mamba",
        "--conda-prefix", str(repo_root / ".snakemake/conda"),
        "--cores", "4",
        "--printshellcmds",
        "--configfile", str(config_path),
        "--dry-run", "all",
    ]
    dry_stdout = output_dir / "snakemake-dry-run.stdout.log"
    dry_stderr = output_dir / "snakemake-dry-run.stderr.log"
    dry_started = datetime.now(timezone.utc).isoformat()
    with dry_stdout.open("wb") as out, dry_stderr.open("wb") as err:
        dry = subprocess.run(command, cwd=repo_root, env=env, stdout=out, stderr=err, check=False)
    dry_completed = datetime.now(timezone.utc).isoformat()
    if dry.returncode != 0:
        record = {
            "schema_version": "1.0.0",
            "status": "dry_run_failed",
            "workload_id": workload["id"],
            "replicate": args.replicate,
            "requested_query_families": workload["requested_query_families"],
            "actual_query_families": workload["actual_query_families"],
            "family_ids": workload["family_ids"],
            "exit_status": dry.returncode,
            "dry_run_started_at_utc": dry_started,
            "dry_run_completed_at_utc": dry_completed,
            "workload": workload,
            "inputs": stage_inputs,
            "stage_manifest_sha256": sha256(stage_manifest_path),
            "repo_commit": command_version(["git", "rev-parse", "HEAD"]),
            "host": host_metadata(),
            "dry_run_stdout": str(dry_stdout),
            "dry_run_stderr": str(dry_stderr),
            "interpretation": "Timed execution was not started because the exact workload config failed a fresh Snakemake dry-run.",
        }
        (output_dir / "benchmark-record.json").write_text(
            json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
        )
        return record

    run_command = command[:-2] + ["--rerun-incomplete", "all"]
    stdout_path = output_dir / "snakemake-full-run.stdout.log"
    stderr_path = output_dir / "snakemake-full-run.stderr.log"
    run_started = datetime.now(timezone.utc)
    started_monotonic = time.monotonic()
    with stdout_path.open("wb") as out, stderr_path.open("wb") as err:
        process = subprocess.Popen(
            run_command, cwd=repo_root, env=env, stdout=out, stderr=err
        )
        peak_rss_mib, cpu_seconds, samples = sample_process_tree(process, 0.2)
        exit_status = process.wait()
    completed_monotonic = time.monotonic()
    run_completed = datetime.now(timezone.utc)
    wall_seconds = completed_monotonic - started_monotonic
    steps = step_counts([stdout_path, stderr_path])
    output_inventory = file_inventory(work_dir / "output") if (work_dir / "output").is_dir() else {"files": 0, "bytes": 0}
    data_inventory = file_inventory(work_dir / "data")
    work_inventory = file_inventory(work_dir)
    logs = {
        "dry_run_stdout": dry_stdout.name,
        "dry_run_stderr": dry_stderr.name,
        "full_run_stdout": stdout_path.name,
        "full_run_stderr": stderr_path.name,
    }
    complete_job_count = (
        isinstance(steps.get("completed_steps"), int)
        and isinstance(steps.get("scheduled_steps"), int)
        and steps["scheduled_steps"] > 0
        and steps["completed_steps"] == steps["scheduled_steps"]
    )
    record = {
        "schema_version": "1.0.0",
        "status": (
            "completed" if exit_status == 0 and complete_job_count
            else "failed" if exit_status != 0
            else "incomplete_job_count"
        ),
        "exit_status": exit_status,
        "workload_id": workload["id"],
        "replicate": args.replicate,
        "requested_query_families": workload["requested_query_families"],
        "actual_query_families": workload["actual_query_families"],
        "family_ids": workload["family_ids"],
        "base_accession": BASE_ACCESSION,
        "target_accession": TARGET_ACCESSION,
        "cores": 4,
        "run_started_at_utc": run_started.isoformat(),
        "run_completed_at_utc": run_completed.isoformat(),
        "wall_seconds": wall_seconds,
        "cpu_seconds_observed": cpu_seconds,
        "cpu_hours_observed": cpu_seconds / 3600,
        "peak_aggregate_rss_mib_sampled": peak_rss_mib,
        "process_sampling_interval_ms": 200,
        "process_samples": samples,
        "job_counts": steps,
        "disk_footprint": {
            "output_directory": output_inventory,
            "data_directory": data_inventory,
            "entire_work_directory": work_inventory,
            "includes_staged_reference_inputs": True,
        },
        "inputs": stage_inputs,
        "stage_manifest_sha256": sha256(stage_manifest_path),
        "stage_source_commit": staged_manifest.get("source_run", {}).get("source_commit"),
        "job_count_complete": complete_job_count,
        "repo_commit": command_version(["git", "rev-parse", "HEAD"]),
        "cache_state": {
            "conda_cache_hit": os.environ.get("CONDA_CACHE_HIT"),
            "asset_cache_hit": os.environ.get("ASSETS_CACHE_HIT"),
        },
        "host": host_metadata(),
        "logs": logs,
        "interpretation": (
            "One Snakemake full-DAG replicate. Timed interval excludes archive download, "
            "staging, environment setup, and dry-run. RSS/CPU are sampled process-tree estimates; "
            "short-lived processes may be missed. Disk figures are post-run recursive file-size totals."
        ),
    }
    (output_dir / "benchmark-record.json").write_text(
        json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps({
        "status": record["status"],
        "workload": record["workload_id"],
        "replicate": record["replicate"],
        "wall_seconds": record["wall_seconds"],
        "cpu_hours_observed": record["cpu_hours_observed"],
        "peak_aggregate_rss_mib_sampled": record["peak_aggregate_rss_mib_sampled"],
        "job_counts": record["job_counts"],
    }, indent=2))
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    parser.add_argument("--workload-manifest", type=Path, required=True)
    parser.add_argument("--config-path", type=Path, required=True)
    parser.add_argument("--staged-data", type=Path, required=True,
                        help="Staged data directory whose child is data/")
    parser.add_argument("--stage-manifest", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--replicate", type=int, choices=(1, 2, 3), required=True)
    args = parser.parse_args()
    try:
        record = run(args)
        return int(record.get("exit_status", 1) != 0)
    except Exception as exc:
        # Preserve a structured failed replicate even when preflight, staging,
        # dry-run setup, or process launch fails before the timed interval.
        try:
            workload_path = args.workload_manifest.resolve()
            workload = (
                json.loads(workload_path.read_text(encoding="utf-8"))
                if workload_path.is_file() else {}
            )
        except Exception:
            workload = {}
        failure = {
            "schema_version": "1.0.0",
            "status": "runner_error",
            "exit_status": 1,
            "workload_id": workload.get("id"),
            "replicate": args.replicate,
            "requested_query_families": workload.get("requested_query_families"),
            "actual_query_families": workload.get("actual_query_families"),
            "family_ids": workload.get("family_ids", []),
            "base_accession": workload.get("base_accession"),
            "target_accession": workload.get("target_accession"),
            "cores": workload.get("cores"),
            "error": f"{type(exc).__name__}: {exc}",
            "failed_at_utc": datetime.now(timezone.utc).isoformat(),
            "repo_commit": command_version(["git", "rev-parse", "HEAD"]),
            "host": host_metadata(),
            "interpretation": "Execution failed before a complete benchmark result was recorded; this failure is retained and is not a performance measurement.",
        }
        try:
            args.output_dir.mkdir(parents=True, exist_ok=True)
            (args.output_dir / "benchmark-record.json").write_text(
                json.dumps(failure, indent=2, sort_keys=True) + "\\n",
                encoding="utf-8",
            )
        except Exception as write_error:
            print(f"Could not persist structured failure record: {write_error}", file=sys.stderr)
        print(f"Benchmark replicate failed: {failure['error']}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
