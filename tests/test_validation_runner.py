from __future__ import annotations

import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
import validate_reactr
from validate_reactr import Runner, validate_report


def make_runner(tmp_path):
    root = tmp_path / "repo"
    root.mkdir()
    return Runner(root, tmp_path / "results" / "run-1", "quick")


def test_successful_check_and_reports(tmp_path):
    runner = make_runner(tmp_path)
    try:
        assert runner.command("success", [sys.executable, "-c", "print('ok')"])
        report = runner.reports("2026-01-01T00:00:00+00:00", 0.1)
        assert report["overall_status"] == "PASS"
        assert report["counts"]["PASS"] == 1
        assert (runner.out / "validation_report.json").is_file()
        assert (runner.out / "validation_report.md").is_file()
        assert (runner.out / "validation_results.tsv").read_text().splitlines()[0].startswith("check")
        assert (runner.out / "validation.log").is_file()
        assert "ok" in (runner.out / "success.log").read_text()
        validate_report(json.loads((runner.out / "validation_report.json").read_text()))
    finally:
        runner.log.close()


def test_required_check_failure_is_failure(tmp_path):
    runner = make_runner(tmp_path)
    try:
        assert not runner.command("failure", [sys.executable, "-c", "raise SystemExit(7)"])
        report = runner.reports("2026-01-01T00:00:00+00:00", 0.1)
        assert report["overall_status"] == "FAIL"
        assert report["counts"]["FAIL"] == 1
        assert "exit code 7" in (runner.out / "failure.log").read_text() or "exit code 7" in report["checks"][0]["message"]
    finally:
        runner.log.close()


def test_optional_missing_executable_is_skipped_not_passed(tmp_path):
    runner = make_runner(tmp_path)
    try:
        assert not runner.command("optional", [str(tmp_path / "missing-executable")], required=False)
        report = runner.reports("2026-01-01T00:00:00+00:00", 0.1)
        assert report["checks"][0]["status"] == "SKIP"
        assert report["overall_status"] == "PASS"
    finally:
        runner.log.close()


def test_required_missing_executable_fails_and_preserves_diagnostics(tmp_path):
    runner = make_runner(tmp_path)
    try:
        runner.command("missing required", [str(tmp_path / "missing-required")])
        report = runner.reports("2026-01-01T00:00:00+00:00", 0.1)
        assert report["overall_status"] == "FAIL"
        assert "unavailable" in report["checks"][0]["message"]
        assert (runner.out / "missing_required.log").is_file()
        assert (runner.out / "validation.log").is_file()
    finally:
        runner.log.close()


def test_malformed_report_inputs_are_rejected():
    with pytest.raises(ValueError, match="object"):
        validate_report([])
    with pytest.raises(ValueError, match="schema_version"):
        validate_report({"overall_status": "PASS", "checks": []})
    with pytest.raises(ValueError, match="checks must be a list"):
        validate_report({"schema_version": "1.0", "overall_status": "PASS", "checks": None})
    with pytest.raises(ValueError, match="malformed"):
        validate_report({"schema_version": "1.0", "overall_status": "PASS", "checks": ["PASS"]})


def test_invalid_status_is_rejected(tmp_path):
    runner = make_runner(tmp_path)
    try:
        with pytest.raises(ValueError, match="Invalid check status"):
            runner.record("bad", "SUCCESS")
    finally:
        runner.log.close()


def test_command_timeout_is_reported(tmp_path):
    runner = make_runner(tmp_path)
    try:
        assert not runner.command("timeout", [sys.executable, "-c", "import time; time.sleep(1)"], timeout=0.01)
        report = runner.reports("2026-01-01T00:00:00+00:00", 0.1)
        assert report["overall_status"] == "FAIL"
        assert "timeout" in report["checks"][0]["message"]
        assert (runner.out / "timeout.log").is_file()
    finally:
        runner.log.close()


def test_warning_is_reported_as_warning(tmp_path):
    runner = make_runner(tmp_path)
    try:
        runner.record("concern", "WARN", "non-fatal")
        report = runner.reports("2026-01-01T00:00:00+00:00", 0.1)
        assert report["overall_status"] == "WARN"
        assert report["counts"]["WARN"] == 1
    finally:
        runner.log.close()


@pytest.mark.parametrize(("status", "expected"), [("PASS", 0), ("FAIL", 1)])
def test_cli_exit_code_reflects_required_check_failure(tmp_path, monkeypatch, status, expected):
    root = tmp_path / "repo"
    root.mkdir()
    monkeypatch.setattr(
        validate_reactr,
        "run_quick",
        lambda runner: runner.record("simulated", status, "test result"),
    )
    result = validate_reactr.main([
        "--repo-root", str(root), "--output-dir", str(tmp_path / "reports")
    ])
    assert result == expected
