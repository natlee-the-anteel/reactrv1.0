#!/usr/bin/env python3
"""Run the pinned two-species REACTR study with fail-closed provenance capture.

This runner never substitutes fixtures or retries with changed scientific
parameters. It records an exact blocker and exits before biological execution
when frozen study inputs or preflight checks are unavailable.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shlex
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run_command(command: list[str], *, cwd: Path, log_prefix: Path,
                env: dict[str, str] | None = None) -> dict[str, Any]:
    """Run once, persist stdout/stderr, and return the observed result."""
    started = datetime.now(timezone.utc).isoformat()
    completed = subprocess.run(
        command, cwd=cwd, env=env, text=True, stdout=subprocess.PIPE,
        stderr=subprocess.PIPE, check=False,
    )
    stdout_path = log_prefix.with_suffix(".stdout.log")
    stderr_path = log_prefix.with_suffix(".stderr.log")
    stdout_path.parent.mkdir(parents=True, exist_ok=True)
    stdout_path.write_text(completed.stdout, encoding="utf-8")
    stderr_path.write_text(completed.stderr, encoding="utf-8")
    if completed.returncode != 0:
        # Surface bounded diagnostics in CI without requiring a multi-GB archive.
        print(f"Command failed ({completed.returncode}): {shlex.join(command)}", file=sys.stderr, flush=True)
        for label, output in (("stdout", completed.stdout), ("stderr", completed.stderr)):
            tail = "\n".join(output.splitlines()[-80:])
            print(f"--- {label} (last 80 lines) ---\n{tail[-16000:]}", file=sys.stderr, flush=True)
    return {
        "command": shlex.join(command),
        "started_at_utc": started,
        "completed_at_utc": datetime.now(timezone.utc).isoformat(),
        "exit_code": completed.returncode,
        "stdout": str(stdout_path),
        "stderr": str(stderr_path),
    }


def required_inputs(root: Path) -> list[Path]:
    return [
        root / "study/manifests/datasets.yaml",
        root / "study/manifests/checksums.sha256",
        root / "study/data/processed/query_families.fasta",
        root / "study/data/processed/orthodb_provenance.json",
    ]


def write_json(path: Path, payload: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def snakemake_failure_diagnostics(work_dir: Path, *, max_lines: int = 180) -> dict[str, str] | None:
    """Return a bounded excerpt from the latest Snakemake log after a failed run."""
    log_dir = work_dir / ".snakemake" / "log"
    candidates = sorted(
        log_dir.glob("*.snakemake.log"),
        key=lambda path: path.stat().st_mtime,
    )
    if not candidates:
        return None

    log_path = candidates[-1]
    try:
        lines = log_path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError as exc:
        return {"path": str(log_path), "excerpt": f"Unable to read Snakemake log: {exc}"}

    # Parallel jobs can continue after one rule fails, so the exception may
    # precede the final lines in the log. Include recent failure markers too.
    import re

    pattern = re.compile(
        r"Error in rule|RuleException|MissingOutputException|WorkflowError|"
        r"Traceback|CalledProcessError|Error:|failed|non-zero exit",
        re.IGNORECASE,
    )
    excerpts: list[str] = []
    seen: set[int] = set()
    for index, line in enumerate(lines):
        if pattern.search(line):
            start = max(0, index - 5)
            end = min(len(lines), index + 12)
            if any(existing in seen for existing in range(start, end)):
                continue
            seen.update(range(start, end))
            excerpts.append("\n".join(lines[start:end]))
    tail = "\n".join(lines[-max_lines:])
    excerpt = "\n--- failure marker context ---\n".join(excerpts[-8:])
    if tail:
        excerpt = (excerpt + "\n--- log tail ---\n" + tail) if excerpt else tail
    return {"path": str(log_path), "excerpt": excerpt[-30000:]}


def link_external_assets(root: Path, work_dir: Path) -> None:
    """Expose checkout-pinned external assets inside the isolated workflow directory."""
    preset_dir = root / "preset"
    if not preset_dir.is_dir():
        raise FileNotFoundError(f"Required external asset directory is missing: {preset_dir}")
    preset_link = work_dir / "preset"
    if preset_link.exists() or preset_link.is_symlink():
        raise FileExistsError(f"Workflow asset path already exists: {preset_link}")
    preset_link.symlink_to(preset_dir, target_is_directory=True)


def execute(args: argparse.Namespace) -> int:
    root = args.repo_root.resolve()
    run_root = args.run_root.resolve()
    run_dir = run_root / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    run_dir.mkdir(parents=True, exist_ok=False)
    log_dir = run_dir / "logs"
    log_dir.mkdir()
    manifest: dict[str, Any] = {
        "schema_version": "1.0.0",
        "study": "REACTR Arabidopsis–rice two-species workflow",
        "status": "started",
        "started_at_utc": datetime.now(timezone.utc).isoformat(),
        "repository": {
            "commit": _git(root, "rev-parse", "HEAD"),
            "branch": _git(root, "branch", "--show-current"),
            "dirty": bool(_git(root, "status", "--porcelain")),
        },
        "study_selectors": {
            "base": {"taxon_id": 3702, "assembly_accession": "GCF_000001735.4"},
            "target": {"taxon_id": 39947, "assembly_accession": "GCF_001433935.1"},
        },
        "scientific_parameters_changed": False,
        "cores": args.cores,
        "commands": [],
        "stages": [],
        "blockers": [],
    }
    try:
        freeze_path = run_dir / "environment"
        freeze_path.mkdir()
        freeze = run_command([sys.executable, "-m", "pip", "freeze"], cwd=root,
                             log_prefix=freeze_path / "pip-freeze")
        manifest["environment_export"] = freeze
        manifest["environment"] = {
            "python": sys.version,
            "platform": platform.platform(),
        }
        for tool, command in {
            "snakemake": ["snakemake", "--version"],
            "datasets": ["datasets", "--version"],
        }.items():
            try:
                result = subprocess.run(command, cwd=root, text=True, capture_output=True, check=False)
                manifest["environment"][tool] = {
                    "version": result.stdout.strip() or result.stderr.strip(),
                    "exit_code": result.returncode,
                }
            except FileNotFoundError:
                manifest["environment"][tool] = {"available": False}

        # Offline validation is always first and is never replaced by a fixture-only claim.
        quick = run_command(
            [sys.executable, "bin/validate_reactr.py", "--profile", "quick",
             "--output-dir", str((root / "study/results/quick-validation").resolve())],
            cwd=root, log_prefix=log_dir / "quick-validation",
        )
        manifest["commands"].append(quick)
        manifest["stages"].append({"name": "offline_quick_validation",
                                   "status": "passed" if quick["exit_code"] == 0 else "failed"})
        if quick["exit_code"] != 0:
            manifest["blockers"].append({
                "stage": "offline_quick_validation",
                "reason": "The repository quick-validation runner returned a non-zero exit code.",
                "exit_code": quick["exit_code"],
                "stdout": quick["stdout"], "stderr": quick["stderr"],
            })
            manifest["status"] = "blocked"
            return 2

        missing = [str(path.relative_to(root)) for path in required_inputs(root) if not path.is_file()]
        if missing:
            manifest["blockers"].append({
                "stage": "frozen_input_preflight",
                "reason": "Required frozen biological inputs are absent; no real workflow was started.",
                "missing_inputs": missing,
            })
            manifest["stages"].append({"name": "frozen_input_preflight", "status": "blocked"})
            manifest["status"] = "blocked"
            return 2

        prepare = run_command(
            [sys.executable, "study/scripts/prepare_study_config.py"],
            cwd=root, log_prefix=log_dir / "prepare-study-config",
        )
        manifest["commands"].append(prepare)
        manifest["stages"].append({"name": "study_config_generation",
                                   "status": "passed" if prepare["exit_code"] == 0 else "failed"})
        if prepare["exit_code"] != 0:
            manifest["blockers"].append({"stage": "study_config_generation",
                                         "reason": "Study configuration generation failed.",
                                         "exit_code": prepare["exit_code"],
                                         "stdout": prepare["stdout"], "stderr": prepare["stderr"]})
            manifest["status"] = "blocked"
            return 2

        config = root / "study/config/reactr.yaml"
        if not config.is_file():
            raise FileNotFoundError(f"Study config generator did not create {config}")
        manifest["config"] = {"path": str(config.relative_to(root)), "sha256": sha256(config)}
        manifest["inputs"] = {
            str(path.relative_to(root)): {"bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in required_inputs(root)
        }

        # A clean, dedicated work directory isolates all workflow products from the checkout.
        work_dir = run_dir / "work"
        work_dir.mkdir()
        # Snakemake resolves config paths relative to --directory. Keep workflow
        # products isolated while making verified checkout assets available at
        # their unchanged, repository-relative paths.
        link_external_assets(root, work_dir)
        snakefile = root / "workflow/Snakefile"
        # Force the generated study config through the same selector used by
        # the root Snakefile, and activate each rule's pinned Conda environment.
        # Passing only --configfile is insufficient when the Snakefile also has
        # a configfile directive; the environment variable makes selection explicit.
        workflow_env = os.environ.copy()
        workflow_env["REACTR_CONFIG_FILE"] = str(config.resolve())
        # Reuse the exact rule environments pre-created by setup.sh and cached by CI.
        # Keep them outside the timestamped run directory so later attempts do not rebuild them.
        conda_prefix = root / ".snakemake" / "conda"
        common = ["snakemake", "--snakefile", str(snakefile), "--directory", str(work_dir),
                  "--configfile", str(config), "--use-conda", "--conda-frontend", "mamba",
                  "--conda-prefix", str(conda_prefix),
                  "--cores", str(args.cores), "--printshellcmds"]
        dry_run = run_command(common + ["--dry-run", "all"], cwd=root,
                              log_prefix=log_dir / "snakemake-dry-run", env=workflow_env)
        manifest["commands"].append(dry_run)
        manifest["stages"].append({"name": "snakemake_dry_run",
                                   "status": "passed" if dry_run["exit_code"] == 0 else "failed"})
        if dry_run["exit_code"] != 0:
            manifest["blockers"].append({"stage": "snakemake_dry_run",
                                         "reason": "Snakemake dry-run failed; real workflow was not started.",
                                         "exit_code": dry_run["exit_code"],
                                         "stdout": dry_run["stdout"], "stderr": dry_run["stderr"]})
            manifest["status"] = "blocked"
            return 2

        real_run = run_command(common + ["--rerun-incomplete", "all"], cwd=root,
                               log_prefix=log_dir / "snakemake-full-run", env=workflow_env)
        manifest["commands"].append(real_run)
        manifest["stages"].append({"name": "full_two_species_workflow",
                                   "status": "passed" if real_run["exit_code"] == 0 else "failed"})
        if real_run["exit_code"] != 0:
            diagnostics = snakemake_failure_diagnostics(work_dir)
            if diagnostics:
                manifest["snakemake_failure_diagnostics"] = diagnostics
                print(
                    "--- Snakemake rule-failure diagnostics ---\\n"
                    + diagnostics["excerpt"],
                    file=sys.stderr,
                    flush=True,
                )
            manifest["blockers"].append({
                "stage": "full_two_species_workflow",
                "reason": "Snakemake returned a non-zero exit code; inspect preserved logs and resume command.",
                "exit_code": real_run["exit_code"],
                "resume_command": shlex.join(common + ["--rerun-incomplete", "all"]),
                "stdout": real_run["stdout"], "stderr": real_run["stderr"],
                "snakemake_log": diagnostics["path"] if diagnostics else None,
            })
            manifest["status"] = "failed"
            return 1

        # A zero exit code alone can also mean Snakemake scheduled no work.
        # The aggregation target requires this report in the isolated workdir.
        qc_report = work_dir / "output/gene_model_qc.json"
        if not qc_report.is_file() or qc_report.stat().st_size == 0:
            manifest["blockers"].append({
                "stage": "workflow_output_check",
                "reason": "Full workflow returned success without a nonempty gene model QC report.",
                "missing_or_empty": str(qc_report),
            })
            manifest["stages"].append({"name": "workflow_output_check", "status": "failed"})
            manifest["status"] = "failed"
            return 1
        manifest["stages"].append({"name": "workflow_output_check", "status": "passed"})
        manifest["status"] = "completed"
        manifest["outputs"] = {"workflow_work_directory": str(work_dir)}
        return 0
    except Exception as exc:
        manifest["status"] = "failed"
        manifest["blockers"].append({"stage": "runner", "reason": f"{type(exc).__name__}: {exc}"})
        return 1
    finally:
        manifest["completed_at_utc"] = datetime.now(timezone.utc).isoformat()
        manifest["run_directory"] = str(run_dir)
        write_json(run_dir / "run_manifest.json", manifest)
        (run_dir / "reproduction.txt").write_text(
            "Run from the repository root with the pinned study inputs and installed dev/runtime tools:\n"
            f"{shlex.join([sys.executable, 'study/scripts/execute_full_study.py', '--cores', str(args.cores)])}\n"
            "If the full Snakemake stage failed, inspect logs/sn akemake-full-run.*.log and resume only "
            "with the exact recorded command and unchanged study config/inputs.\n".replace("sn akemake", "snakemake"),
            encoding="utf-8",
        )


def _git(root: Path, *args: str) -> str | None:
    try:
        result = subprocess.run(["git", *args], cwd=root, text=True,
                                capture_output=True, check=True)
        return result.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    parser.add_argument("--run-root", type=Path, default=Path("study/runs/full"))
    parser.add_argument("--cores", type=int, default=4)
    args = parser.parse_args()
    if args.cores < 1:
        parser.error("--cores must be at least 1")
    return execute(args)


if __name__ == "__main__":
    raise SystemExit(main())
