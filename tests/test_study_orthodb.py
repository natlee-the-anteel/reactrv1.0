"""Offline regression tests for the OrthoDB v11 study freezer."""
import hashlib
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "study" / "scripts" / "freeze_orthodb_v11.py"
spec = importlib.util.spec_from_file_location("freeze_orthodb_v11", SCRIPT)
module = importlib.util.module_from_spec(spec)
assert spec and spec.loader
spec.loader.exec_module(module)


def test_study_pins_orthodb_release_and_clade():
    assert module.API == "https://data.orthodb.org/v11"
    assert module.LEVEL == 33090
    assert (module.ARABIDOPSIS, module.RICE) == (3702, 39947)


def test_search_group_id_accepts_documented_response_shapes():
    assert module.group_id("123at33090") == "123at33090"
    assert module.group_id({"id": "123at33090"}) == "123at33090"
    assert module.group_id(("123at33090", "annotation")) == "123at33090"


def test_taxon_members_parses_species_to_gene_lists():
    payload = {"data": {"3702": ["3702_0:000001"], "39947": ["39947_0:000002"]}}
    assert module.taxon_members(payload) == {
        3702: ["3702_0:000001"], 39947: ["39947_0:000002"]
    }


def test_fasta_parser_and_ncbi_accession_extraction():
    records = module.parse_fasta(
        ">3702_0:000001 description\nMPEPTIDE\n"
        ">sp|XP_123.1|PROT rice protein\nMPEPTIDK\n"
    )
    assert records == [
        ("3702_0:000001 description", "MPEPTIDE"),
        ("sp|XP_123.1|PROT rice protein", "MPEPTIDK"),
    ]
    assert module.fasta_accession(records[1][0]) == "XP_123.1"


def test_proteome_index_uses_exact_normalized_sequence_hash(tmp_path):
    fasta = tmp_path / "proteins.faa"
    fasta.write_text(">ref|XP_123.1| protein\nMPEPTIDE\n", encoding="utf-8")
    indexed = module.load_proteome(fasta)
    digest = hashlib.sha256(b"MPEPTIDE").hexdigest()
    assert indexed[digest] == [("XP_123.1", "MPEPTIDE")]


def test_invalid_or_empty_fasta_is_rejected():
    import pytest
    with pytest.raises(ValueError):
        module.parse_fasta("not fasta")
    with pytest.raises(ValueError):
        module.parse_fasta(">bad\nMPEP*X\n")


def test_incomplete_proteins_are_not_representative_candidates():
    assert module.is_complete_sequence("MPEPTIDE", "3702_0:000001 description")
    assert not module.is_complete_sequence("MPEPXIDE", "3702_0:000001 description")
    assert not module.is_complete_sequence("MPEPTIDE", "3702_0:000001 partial protein")
