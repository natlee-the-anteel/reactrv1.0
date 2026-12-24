import json
import subprocess
import sys
from pathlib import Path

from benchmarks.run_controlled_benchmark import main as benchmark_main, sample_process_tree, step_counts
from benchmarks.summarize_benchmarks import load_records, summarize, write_outputs


def _record(workload, replicate, *, success=True, wall=10.0):
    return {
        "schema_version": "1.0.0",
        "status": "completed" if success else "failed",
        "exit_status": 0 if success else 1,
        "workload_id": workload,
        "replicate": replicate,
        "requested_query_families": {"small": 1, "medium": 5, "large": 20}[workload],
        "actual_query_families": {"small": 1, "medium": 5, "large": 20}[workload],
        "wall_seconds": wall,
        "cpu_hours_observed": wall / 3600,
        "peak_aggregate_rss_mib_sampled": 100.0 + replicate,
        "job_counts": {"completed_steps": 100, "scheduled_steps": 100},
        "disk_footprint": {
            "output_directory": {"files": 10, "bytes": 1000 + replicate},
            "entire_work_directory": {"files": 20, "bytes": 5000 + replicate},
        },
    }


def test_process_sampler_records_multiple_samples_and_cpu(tmp_path):
    child_code = "import time; x=0; end=time.time()+0.75\nwhile time.time()<end: x+=1"
    parent_code = (
        "import subprocess,sys,time; "
        "p=subprocess.Popen([sys.executable,'-c',sys.argv[1]]); "
        "time.sleep(0.9); p.wait()"
    )
    process = subprocess.Popen([sys.executable, "-c", parent_code, child_code])
    peak_rss, cpu_seconds, samples = sample_process_tree(process, 0.2)
    assert process.poll() is not None
    assert peak_rss > 0
    assert cpu_seconds > 0
    assert samples >= 2


def test_step_count_parser_finds_full_snakemake_progress(tmp_path):
    log = tmp_path / "snakemake.log"
    log.write_text("Building DAG of jobs...\n100 of 2456 steps (4%) done\n2456 of 2456 steps (100%) done\n")
    assert step_counts([log]) == {"completed_steps": 2456, "scheduled_steps": 2456}


def test_summary_reports_medians_only_with_three_successful_replicates(tmp_path):
    records = [
        _record("small", 1, wall=9),
        _record("small", 2, wall=10),
        _record("small", 3, wall=11),
        _record("medium", 1, wall=20),
        _record("medium", 2, wall=21),
        _record("medium", 3, success=False, wall=0),
    ]
    summary = summarize(records)
    small, medium, large = summary["workloads"]
    assert small["measurement_status"] == "complete"
    assert small["metrics"]["wall_seconds"]["median"] == 10
    assert medium["measurement_status"] == "partial"
    assert medium["metrics"]["wall_seconds"]["median"] is None
    assert medium["successful_replicates"] == 2
    assert large["measurement_status"] == "not_run"
    assert summary["status"] == "incomplete"


def test_output_writer_preserves_raw_records_and_creates_svg_plots(tmp_path):
    records_dir = tmp_path / "records"
    records_dir.mkdir()
    for workload in ("small", "medium", "large"):
        for replicate in (1, 2, 3):
            (records_dir / f"{workload}-{replicate}").mkdir()
            record = _record(workload, replicate, wall=float(replicate))
            (records_dir / f"{workload}-{replicate}" / "benchmark-record.json").write_text(
                json.dumps(record)
            )
    loaded = load_records(records_dir)
    output = tmp_path / "summary"
    summary = write_outputs(loaded, output)
    assert summary["status"] == "complete"
    assert len((output / "benchmark-raw.jsonl").read_text().splitlines()) == 9
    assert len((output / "benchmark-raw.csv").read_text().splitlines()) == 10
    assert (output / "benchmark-summary.tsv").is_file()
    assert (output / "benchmark-summary.json").is_file()
    for metric in (
        "wall_seconds", "cpu_hours_observed", "peak_aggregate_rss_mib_sampled",
        "output_bytes", "work_directory_bytes", "scheduled_steps",
    ):
        svg = output / "plots" / f"{metric}.svg"
        assert svg.is_file()
        assert "<svg" in svg.read_text()


def test_record_loader_rejects_duplicate_workload_replicates(tmp_path):
    record = _record("small", 1)
    for name in ("a", "b"):
        directory = tmp_path / name
        directory.mkdir()
        (directory / "benchmark-record.json").write_text(json.dumps(record))
    try:
        load_records(tmp_path)
    except ValueError as exc:
        assert "Duplicate benchmark record" in str(exc)
    else:
        raise AssertionError("Duplicate replicate should be rejected")



def test_preflight_exception_is_preserved_as_a_structured_failed_replicate(tmp_path, monkeypatch):
    output = tmp_path / "failed-replicate"
    monkeypatch.setattr(
        "sys.argv",
        [
            "run_controlled_benchmark.py",
            "--workload-manifest", str(tmp_path / "missing-workload.json"),
            "--config-path", str(tmp_path / "missing-config.yaml"),
            "--staged-data", str(tmp_path / "missing-stage"),
            "--stage-manifest", str(tmp_path / "missing-stage/manifest.json"),
            "--work-dir", str(tmp_path / "work"),
            "--output-dir", str(output),
            "--replicate", "2",
        ],
    )
    assert benchmark_main() == 1
    record = json.loads((output / "benchmark-record.json").read_text())
    assert record["status"] == "runner_error"
    assert record["exit_status"] == 1
    assert record["replicate"] == 2
    assert "FileNotFoundError" in record["error"]
    assert "performance measurement" in record["interpretation"]
