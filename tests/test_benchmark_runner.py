import importlib.util
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_manifest_declares_nested_checksum_pinned_scales():
    data = json.loads((ROOT / "benchmarks/workloads.json").read_text())
    assert [w["scale"] for w in data["workloads"]] == ["small", "medium", "large"]
    assert [w["actual_query_families"] for w in data["workloads"]] == [1, 5, 20]
    assert all(w["status"] == "ready_to_generate" for w in data["workloads"])
    assert all(w["base_accession"] == "GCF_000001735.4" for w in data["workloads"])
    assert all(w["target_accession"] == "GCF_001433935.1" for w in data["workloads"])
    assert all(w["cores"] == 4 for w in data["workloads"])
    assert all(w["config_generator"] == "benchmarks/prepare_workloads.py" for w in data["workloads"])


def test_dry_run_lists_pinned_workloads_and_roles():
    result = subprocess.run(
        [
            sys.executable, str(ROOT / "bin/benchmark_reactr.py"),
            "--manifest", str(ROOT / "benchmarks/workloads.json"), "--dry-run",
        ],
        capture_output=True, text=True,
    )
    assert result.returncode == 0
    assert "small" in result.stdout and "ready_to_generate" in result.stdout
    assert "medium" in result.stdout and "large" in result.stdout
    assert "base=GCF_000001735.4" in result.stdout
    assert "target=GCF_001433935.1" in result.stdout
    assert "cores=4" in result.stdout and "replicates=3" in result.stdout


def test_process_tree_metrics(tmp_path):
    spec = importlib.util.spec_from_file_location("bench", ROOT / "bin/benchmark_reactr.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    result = module.run(
        [sys.executable, "-c", "import subprocess,sys;subprocess.run([sys.executable,'-c','sum(range(100000))'])"],
        tmp_path,
    )
    assert result["exit_status"] == 0
    assert result["peak_rss_mib"] > 0
    assert result["wall_seconds"] >= 0
    assert result["cpu_hours"] >= 0
