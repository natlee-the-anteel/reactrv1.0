from pathlib import Path
import csv
import json
import subprocess
import sys

import yaml
from jsonschema import Draft202012Validator

ROOT = Path(__file__).resolve().parents[1]


def test_catalog_layout_and_metadata():
    assert (ROOT / "workflow/Snakefile").is_file()
    assert (ROOT / "workflow/schemas/config.schema.yaml").is_file()
    assert (ROOT / "config/README.md").is_file()
    assert (ROOT / "docs/README.md").is_file()
    assert (ROOT / "docs/diagrams/MainPipelineRuleGraph.svg").is_file()
    assert (ROOT / "docs/diagrams/LoadDatasetsRuleGraph.svg").is_file()
    assert (ROOT / "docs/validation/REACTR-Validation-Summary-Table.pdf").is_file()
    assert not (ROOT / "RuleGraphs").exists()
    assert not (ROOT / "REACTR Validation Summary Table-2.pdf").exists()
    assert (ROOT / "config/config.yaml").is_file()
    assert (ROOT / ".test/config.yaml").is_file()
    metadata = yaml.safe_load((ROOT / ".snakemake-workflow-catalog.yml").read_text())
    assert metadata["usage"]["software-stack-deployment"] == {
        "conda": False, "apptainer": False, "apptainer+conda": False, "report": False
    }
    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    Draft202012Validator.check_schema(schema)
    assert set(schema["required"]) == {"queries", "mcscanx", "thresholds"}
    assert schema["properties"]["isoform_policy"]["enum"] == ["preserve", "longest"]
    assert schema["allOf"][1]["then"]["required"] == ["assembly_accessions"]


def test_schema_and_custom_validator_accept_production_configs():
    import sys
    sys.path.insert(0, str(ROOT / "bin"))
    from config_validation import validate_user_config

    schema = yaml.safe_load((ROOT / "workflow/schemas/config.schema.yaml").read_text())
    validator = Draft202012Validator(schema)
    for path in (ROOT / "config.yaml", ROOT / "config" / "config.yaml"):
        config = yaml.safe_load(path.read_text())
        assert not list(validator.iter_errors(config))
        validate_user_config(config)


def test_config_copies_match_and_parse():
    root = yaml.safe_load((ROOT / "config.yaml").read_text())
    catalog = yaml.safe_load((ROOT / "config/config.yaml").read_text())
    assert root == catalog == yaml.safe_load((ROOT / ".test/config.yaml").read_text())


def test_benchmark_template_has_measurement_columns():
    with (ROOT / "benchmarks/benchmark-results.csv").open(newline="") as handle:
        fields = next(csv.reader(handle))
    assert {"wall_seconds", "cpu_hours", "peak_rss_mib", "disk_bytes", "job_count"} <= set(fields)


def test_report_generator_uses_manifest_metadata(tmp_path):
    manifest = {
        "schema_version": "1.0.0", "generated_at": "2026-01-01T00:00:00+00:00",
        "assembly": {"group": "target", "taxid": 123, "accession": None,
                     "resolved_assembly_accession": "GCA_123.1"},
        "inputs": {"genome": {"sha256": "abc123", "bytes": 4}},
        "download": {}, "software": {"python": "3.12"}, "databases": {},
        "workflow": {"git_sha": "abc"},
    }
    path = tmp_path / "manifest.json"
    path.write_text(json.dumps(manifest))
    markdown, metadata = tmp_path / "summary.md", tmp_path / "metadata.json"
    subprocess.run([
        sys.executable, str(ROOT / "bin/run_report.py"), "--manifest", str(path),
        "--markdown", str(markdown), "--json", str(metadata),
    ], check=True)
    assert "GCA_123.1" in markdown.read_text()
    assert "abc123" in markdown.read_text()
    assert json.loads(metadata.read_text())["performance_metrics"]["status"] == "not_recorded"


def test_offline_catalog_fixture_is_self_contained():
    fixture = ROOT / ".test" / "fixture"
    assert (fixture / "Snakefile").is_file()
    assert len((fixture / "data" / "sequences.tsv").read_text().splitlines()) == 3
