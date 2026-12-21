"""Regression tests for the OrthoDB v11 freezer and exact-membership mapping."""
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


def test_search_group_id_rejects_path_like_values():
    import pytest
    with pytest.raises(ValueError, match="unsafe group ID"):
        module.group_id("../not-a-safe-path")


def test_taxon_members_parses_actual_v11_organism_gene_records():
    # Production v11 responses are arrays of organism records; gene_id.param is stable.
    payload = {"data": [
        {"organism": {"id": "3702_0", "name": "Arabidopsis thaliana"},
         "genes": [{"gene_id": {"id": "AT1G01010", "param": "3702_0:003d67"}},
                   {"gene_id": {"id": "AT1G01020", "param": "3702_0:00401c"}}]},
        {"organism": {"id": "39947_0", "name": "Oryza sativa Japonica Group"},
         "genes": [{"gene_id": {"id": "LOC_Os01g01010", "param": "39947_0:001f03"}}]},
    ]}
    assert module.taxon_members(payload) == {
        3702: ["3702_0:003d67", "3702_0:00401c"],
        39947: ["39947_0:001f03"],
    }

    # Taxid/version parsing must extract 3702 and 39947 from exact v11 organism IDs.
    assert module.fasta_taxid("3702_0:003d67") == 3702
    assert module.fasta_taxid("39947_0:001f03") == 39947


def test_taxon_members_keeps_non_study_species_and_target_species():
    payload = {"data": [
        {"organism": {"id": "3816_0"}, "genes": [{"gene_id": {"id": "LOC1", "param": "3816_0:003b3f"}}]},
        {"organism": {"id": "3702_0"}, "genes": [{"gene_id": {"id": "AT1", "param": "3702_0:003d67"}}]},
        {"organism": {"id": "39947_0"}, "genes": [{"gene_id": {"id": "LOC1", "param": "39947_0:001f03"}}]},
    ]}
    members = module.taxon_members(payload)
    assert members[3702] == ["3702_0:003d67"]
    assert members[39947] == ["39947_0:001f03"]
    assert members[3816] == ["3816_0:003b3f"]


def test_taxon_members_rejects_malformed_or_duplicate_records():
    import pytest
    with pytest.raises(ValueError, match="Missing gene_id object"):
        module.taxon_members({"data": [{"organism": {"id": "3702_0"}, "genes": [{"annotation": "no id"}]}]})
    with pytest.raises(ValueError, match="does not match organism"):
        module.taxon_members({"data": [{"organism": {"id": "3702_0"}, "genes": [{"gene_id": {"id": "AT1", "param": "39947_0:1"}}]}]})
    with pytest.raises(ValueError, match="Duplicate organism"):
        module.taxon_members({"data": [{"organism": {"id": "3702_0"}, "genes": []}, {"organism": {"id": "3702_0"}, "genes": []}]})
    with pytest.raises(ValueError, match="expected an array"):
        module.taxon_members({"data": {"3702": ["3702_0:1"]}})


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
    assert module.fasta_member_id(records[0][0]) == "3702_0:000001"
    assert module.fasta_taxid("39947_0:000001") == 39947
    assert module.fasta_taxid("unexpected") is None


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


def test_group_mapping_counts_only_expected_orthologs_members():
    arab = {
        hashlib.sha256(b"MPEPTIDE").hexdigest(): [("NP_ARAB_1", "MPEPTIDE")],
        hashlib.sha256(b"MAAAAAAA").hexdigest(): [("NP_ARAB_2", "MAAAAAAA")],
    }
    rice = {
        hashlib.sha256(b"MPEPTIDK").hexdigest(): [("NP_RICE_1", "MPEPTIDK")],
    }
    members = {
        3702: ["3702_0:000001", "3702_0:000002"],
        39947: ["39947_0:000003"],
    }
    fasta_records = [
        ("3702_0:000001 description", "MPEPTIDE"),
        ("3702_0:000002 description", "MOTHERAA"),
        ("39947_0:000003 description", "MPEPTIDK"),
        ("3702_0:999999 extra not in orthologs response", "MAAAAAAA"),
    ]
    rows, mapped, counts = module.map_group_members("OG1", members, fasta_records, arab, rice)
    statuses = [row["mapping_status"] for row in rows]
    assert statuses.count("complete_unique_sequence_match") == 2
    assert statuses.count("unmatched") == 1
    assert statuses.count("fasta_member_not_listed_by_orthologs") == 1
    assert len(mapped[3702]) == 1
    assert len(mapped[39947]) == 1
    assert counts["complete_unique_arabidopsis"] == 1
    assert counts["complete_unique_rice"] == 1


def test_duplicate_and_missing_members_are_never_counted_as_unique():
    arab = {hashlib.sha256(b"MPEPTIDE").hexdigest(): [("NP_ARAB_1", "MPEPTIDE")]}
    rice = {hashlib.sha256(b"MPEPTIDK").hexdigest(): [("NP_RICE_1", "MPEPTIDK")]}
    members = {
        3702: ["3702_0:000001", "3702_0:000001", "3702_0:000002"],
        39947: ["39947_0:000003"],
    }
    fasta_records = [
        ("3702_0:000001 first", "MPEPTIDE"),
        ("3702_0:000001 duplicate", "MPEPTIDE"),
        ("39947_0:000003 rice", "MPEPTIDK"),
    ]
    rows, mapped, counts = module.map_group_members("OG2", members, fasta_records, arab, rice)
    statuses = [row["mapping_status"] for row in rows]
    assert statuses.count("duplicate_member_in_orthologs_response") == 2
    assert statuses.count("missing_from_orthodb_fasta") == 1
    assert statuses.count("duplicate_member_in_orthodb_fasta") == 2
    assert not mapped[3702]
    assert len(mapped[39947]) == 1
    assert counts["complete_unique_arabidopsis"] == 0


def test_multiple_exact_ncbi_protein_matches_are_ambiguous():
    sequence = "MPEPTIDE"
    digest = hashlib.sha256(sequence.encode()).hexdigest()
    arab = {digest: [("NP_ARAB_1", sequence), ("NP_ARAB_2", sequence)]}
    rice = {}
    rows, mapped, counts = module.map_group_members(
        "OG3",
        {3702: ["3702_0:000001"], 39947: []},
        [("3702_0:000001 description", sequence)],
        arab,
        rice,
    )
    assert rows[0]["mapping_status"] == "ambiguous_sequence_match"
    assert not mapped[3702]
    assert counts["ambiguous_sequence_match"] == 1


def test_cache_fetches_only_when_raw_response_is_absent(tmp_path, monkeypatch):
    raw_path = tmp_path / "search" / "page.json"
    raw_path.parent.mkdir(parents=True)
    payload = b'{"data":["OG1"],"count":1}'
    raw_path.write_bytes(payload)
    def fail_request(url, timeout=90, attempts=6, sleep_fn=module.time.sleep):
        raise AssertionError("cached response should not request the network")
    monkeypatch.setattr(module, "request_bytes", fail_request)
    response, raw, metadata = module.fetch_raw("search", {"take": 1}, raw_path, 0)
    assert response == {"data": ["OG1"], "count": 1}
    assert raw == payload
    assert metadata["cached_from_previous_run"] is True
    assert metadata["sha256"] == hashlib.sha256(payload).hexdigest()


def test_raw_fasta_cache_is_revalidated(tmp_path):
    raw_path = tmp_path / "fasta" / "OG1.faa"
    raw_path.parent.mkdir(parents=True)
    raw_path.write_text(">3702_0:000001 description\nMPEPTIDE\n", encoding="utf-8")
    response, raw, metadata = module.fetch_raw("fasta", {"id": "OG1"}, raw_path, 0)
    assert response is None
    assert b">3702_0:000001" in raw
    assert metadata["cached_from_previous_run"] is True



def test_freezer_stops_after_requested_lexically_earliest_qualifying_groups(tmp_path, monkeypatch):
    from argparse import Namespace

    arab_file = tmp_path / "arab.faa"
    rice_file = tmp_path / "rice.faa"
    arab_file.write_text(">arab\\nMPEPTIDE\\n", encoding="utf-8")
    rice_file.write_text(">rice\\nMPEPTIDK\\n", encoding="utf-8")

    requested = []

    def fake_load_proteome(path):
        return {}

    def fake_fetch_raw(endpoint, params, path, min_interval, sleep_fn=module.time.sleep):
        if endpoint == "search":
            payload = {"data": ["OG1", "OG2", "OG3"], "count": 3}
            raw = b'{"data":["OG1","OG2","OG3"],"count":3}'
        elif endpoint == "orthologs":
            requested.append((endpoint, params["id"]))
            payload = {"data": [
                {"organism": {"id": "3702_0"}, "genes": [
                    {"gene_id": {"param": "3702_0:000001"}}
                ]},
                {"organism": {"id": "39947_0"}, "genes": [
                    {"gene_id": {"param": "39947_0:000002"}}
                ]},
            ]}
            raw = b'{"data":[]}'
        else:
            requested.append((endpoint, params["id"]))
            payload = None
            raw = b">3702_0:000001\\nMPEPTIDE\\n>39947_0:000002\\nMPEPTIDK\\n"
        meta = {
            "path": str(path), "bytes": len(raw), "sha256": hashlib.sha256(raw).hexdigest(),
            "url": "https://example.invalid", "endpoint": endpoint,
            "parameters": params, "cached_from_previous_run": False,
            "retrieved_at_utc": "2026-01-01T00:00:00+00:00",
        }
        return payload, raw, meta

    def fake_map(gid, members, fasta_records, arab, rice):
        mapped = {
            module.ARABIDOPSIS: [{
                "header": "arab", "sequence": "MPEPTIDE", "digest": "a",
                "status": "complete_unique_sequence_match", "accession": f"XP_{gid}",
            }],
            module.RICE: [{
                "header": "rice", "sequence": "MPEPTIDK", "digest": "b",
                "status": "complete_unique_sequence_match", "accession": f"YP_{gid}",
            }],
        }
        return [], mapped, {
            "fasta_record_count": 2, "complete_unique_arabidopsis": 1,
            "complete_unique_rice": 1, "missing_from_orthodb_fasta": 0,
            "duplicate_member_in_orthologs_response": 0,
            "duplicate_member_in_orthodb_fasta": 0,
            "fasta_member_not_listed_by_orthologs": 0, "unmatched": 0,
            "ambiguous_sequence_match": 0, "incomplete_sequence": 0,
        }

    monkeypatch.setattr(module, "load_proteome", fake_load_proteome)
    monkeypatch.setattr(module, "fetch_raw", fake_fetch_raw)
    monkeypatch.setattr(module, "map_group_members", fake_map)
    result = module.run(Namespace(
        arabidopsis_proteins=arab_file, rice_proteins=rice_file,
        raw_dir=tmp_path / "raw", output_dir=tmp_path / "processed",
        page_size=1000, max_pages=10, max_groups=2, request_interval=1.1,
    ))

    assert requested == [
        ("orthologs", "OG1"), ("fasta", "OG1"),
        ("orthologs", "OG2"), ("fasta", "OG2"),
    ]
    assert result["selection"]["selected_group_ids"] == ["OG1", "OG2"]
    assert result["selection"]["groups_checked_with_orthologs"] == 2
    assert result["selection"]["scan_stopped_early"] is True
    assert result["selection"]["unexamined_candidate_groups"] == 1
    assert result["selection"]["selection_is_lexically_complete"] is True


def test_request_interval_rejects_unsafe_rate():
    import pytest
    with pytest.raises(ValueError, match="at least 1.0"):
        module.validate_request_interval(0.9)
    module.validate_request_interval(1.0)
