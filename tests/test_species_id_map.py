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


def test_ncbi_hierarchy_maps_two_isoforms_to_one_gene(tmp_path):
    from species_id_map import gff3_hierarchy

    source = tmp_path / "isoforms.gff3"
    source.write_text(
        "##gff-version 3\n"
        "NC_000001.1\tRefSeq\tgene\t1\t1000\t.\t+\t.\tID=gene1\n"
        "NC_000001.1\tRefSeq\tmRNA\t1\t1000\t.\t+\t.\tID=tx1;Parent=gene1;protein_id=NP_1\n"
        "NC_000001.1\tRefSeq\tmRNA\t1\t900\t.\t+\t.\tID=tx2;Parent=gene1;ProteinId=NP_2\n"
        "NC_000001.1\tRefSeq\tCDS\t10\t900\t.\t+\t0\tParent=tx1\n"
        "NC_000001.1\tRefSeq\tCDS\t10\t800\t.\t+\t0\tParent=tx2\n",
        encoding="utf-8",
    )

    protein_to_gene, protein_to_transcript, transcript_to_genes = gff3_hierarchy(source)

    assert protein_to_gene == {"NP_1": "gene1", "NP_2": "gene1"}
    assert protein_to_transcript == {"NP_1": "tx1", "NP_2": "tx2"}
    assert transcript_to_genes == {"tx1": ["gene1"], "tx2": ["gene1"]}


def test_cds_multi_parent_is_rejected_when_genes_conflict(tmp_path):
    from species_id_map import gff3_hierarchy

    source = tmp_path / "ambiguous.gff3"
    source.write_text(
        "##gff-version 3\n"
        "NC_000001.1\tRefSeq\tgene\t1\t100\t.\t+\t.\tID=gene1\n"
        "NC_000001.1\tRefSeq\tgene\t200\t300\t.\t+\t.\tID=gene2\n"
        "NC_000001.1\tRefSeq\tmRNA\t1\t100\t.\t+\t.\tID=tx1;Parent=gene1\n"
        "NC_000001.1\tRefSeq\tmRNA\t200\t300\t.\t+\t.\tID=tx2;Parent=gene2\n"
        "NC_000001.1\tRefSeq\tCDS\t1\t300\t.\t+\t0\tParent=tx1,tx2;protein_id=NP_SHARED\n",
        encoding="utf-8",
    )

    with pytest.raises(ValueError, match="ambiguous GFF3 protein-to-gene"):
        gff3_hierarchy(source)


def test_preserve_and_longest_isoform_policies_are_deterministic():
    from species_id_map import select_representative_isoforms

    records = [("NP_1", "M" * 20), ("NP_2", "M" * 30), ("NP_3", "M" * 30)]
    mapping = {"NP_1": "gene1", "NP_2": "gene1", "NP_3": "gene1"}

    preserved = select_representative_isoforms(records, mapping, "preserve")
    assert len(preserved.rows) == 3
    assert set(preserved.selected) == {"NP_1", "NP_2", "NP_3"}

    longest = select_representative_isoforms(records, mapping, "longest")
    assert set(longest.selected) == {"NP_2"}
    statuses = {row[1]: row[4] for row in longest.rows}
    assert statuses == {"NP_1": "excluded", "NP_2": "selected", "NP_3": "excluded"}


def test_isoform_audit_is_reversible_and_names_policy(tmp_path):
    from species_id_map import (
        IdentifierMap,
        select_representative_isoforms,
        write_isoform_map,
    )

    mapping = IdentifierMap()
    mapping.add("species-A", "gene", "gene1")
    mapping.add("species-A", "protein", "NP_1")
    mapping.add("species-A", "protein", "NP_2")
    mapping.add("species-A", "transcript", "tx1")
    selection = select_representative_isoforms(
        [("NP_1", "M" * 20), ("NP_2", "M" * 30)],
        {"NP_1": "gene1", "NP_2": "gene1"},
        "longest",
    )
    audit = tmp_path / "isoform_map.tsv"
    write_isoform_map(
        audit,
        "species-A",
        selection,
        mapping,
        {"NP_1": "tx1", "NP_2": "tx1"},
    )

    text = audit.read_text(encoding="utf-8")
    assert "species\tgene_original" in text
    assert "gene1" in text
    assert "NP_2" in text
    assert "selected\tlongest" in text


def test_dbxref_protein_identifier_is_remapped_and_resolved(tmp_path):
    from species_id_map import gff3_hierarchy, remap_gff3

    source = tmp_path / "dbxref.gff3"
    source.write_text(
        "NC_000001.1\tRefSeq\tgene\t1\t100\t.\t+\t.\tID=gene1\n"
        "NC_000001.1\tRefSeq\tmRNA\t1\t100\t.\t+\t.\tID=tx1;Parent=gene1\n"
        "NC_000001.1\tRefSeq\tCDS\t1\t100\t.\t+\t0\t"
        "Parent=tx1;Dbxref=GenPept:P1\n",
        encoding="utf-8",
    )
    mapping = IdentifierMap()
    remapped = tmp_path / "dbxref.remapped.gff3"
    remap_gff3(source, remapped, "species-A", mapping)

    protein_to_gene, _, _ = gff3_hierarchy(remapped)
    assert len(protein_to_gene) == 1
    protein_id = next(iter(protein_to_gene))
    assert mapping.restore(protein_id) == (
        "species-A",
        "protein",
        "P1",
    )
