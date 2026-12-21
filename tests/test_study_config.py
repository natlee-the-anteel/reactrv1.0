"""Tests for the fixed Arabidopsis–rice study configuration generator."""
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "study" / "scripts" / "prepare_study_config.py"
SPEC = importlib.util.spec_from_file_location("prepare_study_config", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC and SPEC.loader
SPEC.loader.exec_module(MODULE)


def test_fixed_accessions_taxids_and_discovery_policy():
    config = MODULE.build_config(
        {"isoform_policy": "preserve", "database_versions": {"pfam": "39.0"}},
        {"family_OG1": ">XP_1|OG1\nMAAA\n"},
    )
    assert config["assembly_accessions"] == {
        "target": "GCF_001433935.1", "base": "GCF_000001735.4"
    }
    assert config["taxon_ids"] == {"target": 39947, "base": 3702}
    assert config["allow_taxon_discovery"] is False
    assert config["isoform_policy"] == "preserve"
    assert config["database_versions"] == {"pfam": "39.0", "orthodb": "v11.0"}


def test_query_fasta_is_partitioned_by_stable_orthodb_family(tmp_path):
    path = tmp_path / "queries.faa"
    path.write_text(">XP_001|OG5\nMAAA\n>XP_002|OG6\nMBBB\n")
    result = MODULE.parse_query_fasta(path)
    assert list(result) == ["family_OG5", "family_OG6"]
    assert ">XP_001|OG5" in result["family_OG5"]


def test_duplicate_family_ids_fail_closed(tmp_path):
    path = tmp_path / "queries.faa"
    path.write_text(">XP_001|OG5\nMAAA\n>XP_002|OG5\nMBBB\n")
    import pytest
    with pytest.raises(ValueError, match="Duplicate"):
        MODULE.parse_query_fasta(path)


def test_more_than_twenty_families_fail_closed(tmp_path):
    path = tmp_path / "queries.faa"
    path.write_text("".join(f">XP_{i}|OG{i}\nMAAA\n" for i in range(21)))
    import pytest
    with pytest.raises(ValueError, match="at most 20"):
        MODULE.parse_query_fasta(path)
