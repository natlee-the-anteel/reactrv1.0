import csv
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUILDER = ROOT / "scripts" / "build_manuscript_evidence.py"


def test_builder_marks_missing_evidence_as_not_provided(tmp_path):
    output = tmp_path / "out"
    subprocess.run([sys.executable, str(BUILDER), "--output-dir", str(output)], check=True)
    report = (output / "evidence_inventory.md").read_text()
    assert "NOT PROVIDED" in report
    assert "software_validation" in report
    assert "performance" in report


def test_builder_preserves_actual_validation_metadata(tmp_path):
    validation = tmp_path / "validation.json"
    validation.write_text(json.dumps({
        "overall_status": "PASS",
        "repository": {"commit": "abc123"},
        "counts": {"PASS": 4, "FAIL": 0, "SKIP": 1},
    }))
    output = tmp_path / "out"
    subprocess.run([
        sys.executable, str(BUILDER), "--validation", str(validation),
        "--output-dir", str(output),
    ], check=True)
    with (output / "evidence_inventory.csv").open(newline="") as handle:
        row = next(csv.DictReader(handle))
    assert row["status"] == "PASS"
    assert row["commit"] == "abc123"
    assert json.loads(row["details"]) == {"FAIL": 0, "PASS": 4, "SKIP": 1}


def test_builder_rejects_missing_input(tmp_path):
    result = subprocess.run([
        sys.executable, str(BUILDER), "--validation", str(tmp_path / "missing.json"),
        "--output-dir", str(tmp_path / "out"),
    ], capture_output=True, text=True)
    assert result.returncode == 2
    assert "does not exist" in result.stderr
