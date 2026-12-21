from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from batch_manifests import (
    cache_is_reusable, comparison_cache_dir, publish_cache_metadata,
    reference_asset_dir, run_output_dir, stable_id, validate_batch_manifests,
)

SPECIES = {"species": [
    {"name": "blueberry", "taxid": 2229202, "assembly_accession": "GCA_020921065.1"},
    {"name": "arabidopsis", "taxid": 3702, "assembly_accession": "GCA_000001735.2"},
    {"name": "tomato", "taxid": 4081, "assembly_accession": "GCA_018735085.1"},
]}
COMPARISONS = {"comparisons": [
    {"name": "blueberry_vs_arabidopsis", "target": "blueberry", "base": "arabidopsis",
     "method": "mcscanx", "parameters": {"s": 5, "m": 25}},
    {"name": "blueberry_vs_tomato", "target": "blueberry", "base": "tomato",
     "method": "mcscanx", "parameters": {"s": 5, "m": 25}},
]}
QUERIES = {"queries": [
    {"name": "DELLA", "fasta": "queries/della.faa",
     "comparisons": ["blueberry_vs_arabidopsis", "blueberry_vs_tomato"]},
    {"name": "HAM", "fasta": "queries/ham.faa",
     "comparisons": ["blueberry_vs_arabidopsis"]},
]}


def test_batch_fixture_has_multiple_species_comparisons_and_queries():
    batch = validate_batch_manifests(SPECIES, COMPARISONS, QUERIES)
    assert len(batch["species"]["species"]) == 3
    assert len(batch["comparisons"]["comparisons"]) == 2
    assert len(batch["queries"]["queries"]) == 2
    assert len(batch["queries"]["queries"][0]["comparisons"]) == 2


def test_stable_ids_ignore_mapping_key_order():
    assert stable_id("cmp", {"target": "a", "base": "b"}) == stable_id(
        "cmp", {"base": "b", "target": "a"}
    )


def test_comparison_identity_changes_with_parameters():
    a = stable_id("cmp", {"target": "a", "base": "b", "parameters": {"e": 1e-5}})
    b = stable_id("cmp", {"target": "a", "base": "b", "parameters": {"e": 1e-8}})
    assert a != b


def test_rejects_unknown_species_and_same_species_comparison():
    bad = {"comparisons": [{"name": "bad", "target": "blueberry", "base": "missing"}]}
    with pytest.raises(ValueError, match="unknown or ambiguous"):
        validate_batch_manifests(SPECIES, bad, QUERIES)
    same = {"comparisons": [{"name": "bad", "target": "blueberry", "base": "blueberry"}]}
    with pytest.raises(ValueError, match="different species"):
        validate_batch_manifests(SPECIES, same, QUERIES)


def test_rejects_unversioned_or_duplicate_assembly_accessions():
    unversioned = {"species": [{"name": "x", "taxid": 1, "assembly_accession": "GCA_123"}]}
    with pytest.raises(ValueError, match="versioned"):
        validate_batch_manifests(unversioned, COMPARISONS, QUERIES)
    duplicate = {"species": [
        {"name": "x", "taxid": 1, "assembly_accession": "GCA_123.1"},
        {"name": "y", "taxid": 2, "assembly_accession": "GCA_123.1"},
    ]}
    with pytest.raises(ValueError, match="duplicate assembly"):
        validate_batch_manifests(duplicate, COMPARISONS, QUERIES)


def test_query_rejects_unknown_comparison():
    bad = {"queries": [{"name": "q", "fasta": "q.fa", "comparisons": ["nope"]}]}
    with pytest.raises(ValueError, match="unknown or ambiguous comparison"):
        validate_batch_manifests(SPECIES, COMPARISONS, bad)


def test_species_and_comparison_caches_are_shared_but_run_outputs_are_isolated(tmp_path):
    batch = validate_batch_manifests(SPECIES, COMPARISONS, QUERIES)
    species_id = batch["species"]["species"][0]["species_id"]
    comparison_id = batch["comparisons"]["comparisons"][0]["comparison_id"]
    assert reference_asset_dir(tmp_path, species_id) == reference_asset_dir(tmp_path, species_id)
    assert comparison_cache_dir(tmp_path, comparison_id) == comparison_cache_dir(tmp_path, comparison_id)
    assert run_output_dir(tmp_path, "run-a") != run_output_dir(tmp_path, "run-b")
    with pytest.raises(ValueError, match="unsafe run_id"):
        run_output_dir(tmp_path, "../shared")


def test_cache_completion_is_checksum_gated_and_resumable(tmp_path):
    output = tmp_path / "pair.tsv"
    output.write_text("gene_a\tgene_b\n")
    metadata = tmp_path / "cache.json"
    assert not cache_is_reusable(metadata, "fingerprint")
    publish_cache_metadata(metadata, "fingerprint", {"pairs": output})
    assert cache_is_reusable(metadata, "fingerprint")
    assert not cache_is_reusable(metadata, "different")

    # A missing output invalidates the completion record; it must be regenerated.
    output.unlink()
    assert not cache_is_reusable(metadata, "fingerprint")

    # Recreated output with different bytes must also fail checksum validation.
    output.write_text("gene_a\tgene_b\nchanged\tcontent\n")
    assert not cache_is_reusable(metadata, "fingerprint")
