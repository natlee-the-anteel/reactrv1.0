import copy
import json
from pathlib import Path

import pytest
import yaml

from benchmarks.prepare_workloads import prepare, validate_manifest


REPO_ROOT = Path(__file__).resolve().parents[1]


def _prepared(tmp_path):
    output_root = tmp_path / "generated"
    manifest_path = tmp_path / "workloads.json"
    manifest = prepare(REPO_ROOT, output_root, manifest_path)
    return manifest, output_root


def test_generates_nested_checksum_pinned_1_5_20_workloads(tmp_path):
    manifest, output_root = _prepared(tmp_path)
    workloads = manifest["workloads"]
    assert [row["requested_query_families"] for row in workloads] == [1, 5, 20]
    assert [row["actual_query_families"] for row in workloads] == [1, 5, 20]
    small, medium, large = [row["family_ids"] for row in workloads]
    assert set(small).issubset(medium)
    assert set(medium).issubset(large)
    assert len(large) == 20

    for row in workloads:
        config_path = Path(row["config_path"])
        query_path = Path(row["query_fasta_path"])
        config = yaml.safe_load(config_path.read_text())
        assert list(config["queries"]) == [f"family_{group}" for group in row["family_ids"]]
        assert config["assembly_accessions"] == {
            "target": "GCF_001433935.1",
            "base": "GCF_000001735.4",
        }
        assert row["target_taxid"] == 39947
        assert row["base_taxid"] == 3702
        assert row["cores"] == 4
        assert row["status"] == "ready"
        assert "config/config.yaml" not in row["config_path"]
        assert row["config_sha256"] == __import__("hashlib").sha256(config_path.read_bytes()).hexdigest()
        assert row["query_fasta_sha256"] == __import__("hashlib").sha256(query_path.read_bytes()).hexdigest()
        assert len(row["input_checksums"]) >= 8
        assert all(len(item["sha256"]) == 64 for item in row["input_checksums"].values())

    validate_manifest(manifest)
    assert (output_root / "small" / "reactr.yaml").is_file()
    assert (output_root / "medium" / "reactr.yaml").is_file()
    assert (output_root / "large" / "reactr.yaml").is_file()


def test_generated_variants_change_only_query_family_count(tmp_path):
    _manifest, output_root = _prepared(tmp_path)
    small = yaml.safe_load((output_root / "small/reactr.yaml").read_text())
    medium = yaml.safe_load((output_root / "medium/reactr.yaml").read_text())
    large = yaml.safe_load((output_root / "large/reactr.yaml").read_text())
    for config in (small, medium):
        config.pop("queries")
        reference = copy.deepcopy(large)
        reference.pop("queries")
        assert config == reference


def test_validator_rejects_swapped_assembly_roles(tmp_path):
    manifest, _ = _prepared(tmp_path)
    broken = copy.deepcopy(manifest)
    broken["target"]["assembly_accession"], broken["base"]["assembly_accession"] = (
        broken["base"]["assembly_accession"], broken["target"]["assembly_accession"]
    )
    with pytest.raises(ValueError, match="base assembly role"):
        validate_manifest(broken)


def test_validator_rejects_example_config_path(tmp_path):
    manifest, _ = _prepared(tmp_path)
    broken = copy.deepcopy(manifest)
    broken["workloads"][0]["config_path"] = "config/config.yaml"
    with pytest.raises(ValueError, match="example config"):
        validate_manifest(broken)


def test_validator_rejects_core_drift(tmp_path):
    manifest, _ = _prepared(tmp_path)
    broken = copy.deepcopy(manifest)
    broken["workloads"][1]["cores"] = 8
    with pytest.raises(ValueError, match="different core allocation"):
        validate_manifest(broken)


def test_validator_rejects_missing_checksums_or_unpinned_workload(tmp_path):
    manifest, _ = _prepared(tmp_path)
    missing_hash = copy.deepcopy(manifest)
    missing_hash["workloads"][0]["input_checksums"] = {}
    with pytest.raises(ValueError, match="missing input checksums"):
        validate_manifest(missing_hash)

    blocked = copy.deepcopy(manifest)
    blocked["workloads"][2]["status"] = "blocked"
    with pytest.raises(ValueError, match="not pinned and ready"):
        validate_manifest(blocked)
