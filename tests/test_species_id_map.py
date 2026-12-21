from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from species_id_map import IdentifierMap, mapped_id, remap_fasta_headers, species_namespace


def test_same_refseq_chromosome_is_unique_across_species():
    original = "NC_000001.1"
    first = mapped_id("species-A", "chromosome", original)
    second = mapped_id("species-B", "chromosome", original)
    assert first != second
    assert first.endswith(original)
    assert second.endswith(original)


def test_namespace_is_deterministic_and_safe_for_arbitrary_manifest_ids():
    keys = ["A", "A-B", "A_B", "species with spaces", "échantillon/1"]
    tokens = [species_namespace(key) for key in keys]
    assert tokens == [species_namespace(key) for key in keys]
    assert len(tokens) == len(set(tokens))
    assert all("/" not in token and " " not in token for token in tokens)


def test_mapping_round_trip_and_tsv_persistence(tmp_path):
    mapping = IdentifierMap()
    transformed = mapping.add("blueberry", "gene", "gene_001")
    mapping.add("blueberry", "chromosome", "NC_000001.1")
    path = tmp_path / "species_prefix_map.tsv"
    mapping.write(path)

    restored = IdentifierMap.read(path)
    assert restored.restore(transformed) == ("blueberry", "gene", "gene_001")


def test_fasta_header_remapping_and_duplicate_detection():
    mapping = IdentifierMap()
    records = remap_fasta_headers(
        [("prot1", "MKK"), ("prot2", "MNN")], "blueberry", mapping
    )
    assert records[0][0] == mapped_id("blueberry", "protein", "prot1")
    with pytest.raises(ValueError, match="duplicate FASTA"):
        remap_fasta_headers([("same", "M"), ("same", "K")], "blueberry", mapping)
