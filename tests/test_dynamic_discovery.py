"""Offline tests for query-scoped checkpoint discovery manifests."""

import sys
from pathlib import Path


REPOSITORY_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPOSITORY_ROOT / "bin"))

from dynamic_discovery import read_domain_manifest, read_pair_manifest


def test_missing_and_empty_manifests_have_no_dynamic_outputs(tmp_path):
    assert read_domain_manifest(str(tmp_path / "missing-domains.tsv")) == []
    assert read_pair_manifest(str(tmp_path / "missing-pairs.tsv")) == []


def test_domain_manifest_is_query_scoped_and_deduplicated(tmp_path):
    query_a = tmp_path / "query-a" / "domains.tsv"
    query_a.parent.mkdir()
    query_a.write_text("PF00001\nPF00002\nPF00001\n", encoding="utf-8")

    query_b = tmp_path / "query-b" / "domains.tsv"
    query_b.parent.mkdir()
    query_b.write_text("", encoding="utf-8")

    assert read_domain_manifest(str(query_a)) == ["PF00001", "PF00002"]
    assert read_domain_manifest(str(query_b)) == []


def test_pair_manifest_resumes_without_duplicates(tmp_path):
    manifest = tmp_path / "pairs.txt"
    manifest.write_text(
        "GENE_A_vs_GENE_B\nGENE_C_vs_GENE_D\nGENE_A_vs_GENE_B\n",
        encoding="utf-8",
    )

    assert read_pair_manifest(str(manifest)) == [
        "GENE_A_vs_GENE_B",
        "GENE_C_vs_GENE_D",
    ]
