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


def test_remaps_refseq_gff_chromosome_gene_and_protein_consistently(tmp_path):
    from species_id_map import remap_gff3, protein_to_gene_map

    source = tmp_path / "input.gff3"
    source.write_text(
        "##gff-version 3\n"
        "NC_000001.1\tRefSeq\tgene\t1\t1000\t.\t+\t.\tID=gene1;Name=gene1\n"
        "NC_000001.1\tRefSeq\tmRNA\t1\t1000\t.\t+\t.\tID=tx1;Parent=gene1\n"
        "NC_000001.1\tRefSeq\tCDS\t10\t900\t.\t+\t0\tParent=tx1;protein_id=NP_000001.1\n",
        encoding="utf-8",
    )
    mapping = IdentifierMap()
    remapped = tmp_path / "mapped.gff3"
    remap_gff3(source, remapped, "species-A", mapping)
    text = remapped.read_text(encoding="utf-8")

    chromosome = mapping.get("species-A", "chromosome", "NC_000001.1")
    gene = mapping.get("species-A", "gene", "gene1")
    protein = mapping.get("species-A", "protein", "NP_000001.1")
    assert f"{chromosome}\tRefSeq\tgene" in text
    assert f"ID={gene}" in text
    assert f"protein_id={protein}" in text
    assert protein_to_gene_map(remapped)[protein] == gene


def test_two_species_gff_outputs_do_not_collide(tmp_path):
    from species_id_map import remap_gff3

    source = tmp_path / "input.gff3"
    source.write_text(
        "NC_000001.1\tRefSeq\tgene\t1\t100\t.\t+\t.\tID=gene1\n",
        encoding="utf-8",
    )
    mapping = IdentifierMap()
    out_a, out_b = tmp_path / "a.gff3", tmp_path / "b.gff3"
    remap_gff3(source, out_a, "species-A", mapping)
    remap_gff3(source, out_b, "species-B", mapping)

    assert out_a.read_text() != out_b.read_text()
    assert mapping.get("species-A", "gene", "gene1") != mapping.get(
        "species-B", "gene", "gene1"
    )
