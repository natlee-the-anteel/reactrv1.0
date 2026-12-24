import csv
import hashlib
import json
from pathlib import Path

import yaml

from study.scripts.extract_reactr_predictions import extract


def _write_fasta(path: Path, records):
    path.write_text("".join(f">{ident}\n{sequence}\n" for ident, sequence in records))


def _write_tsv(path: Path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _write_blast(path: Path, rows):
    """Write headerless BLAST outfmt-6 rows, matching production output."""
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerows(rows)


def _build_fixture(tmp_path, *, checksum_matches=True):
    work = tmp_path / "work"
    output = work / "output"
    for family in ("g1", "g2"):
        (output / f"family_{family}" / "blast").mkdir(parents=True)
    _write_blast(
        output / "family_g1" / "blast" / "target_blastp.tsv",
        [
            ["ArabA|g1", "RiceP1.1", "55.0", "80", "20", "1", "1", "80", "1", "80", "1e-30", "90.0"],
            ["ArabA|g1", "RiceP1.1", "40.0", "30", "18", "0", "10", "39", "10", "39", "1e-10", "40.0"],
            ["ArabA|g1", "RiceP2.1", "22.0", "60", "30", "2", "1", "60", "1", "60", "1e-12", "32.0"],
        ],
    )
    _write_blast(
        output / "family_g2" / "blast" / "target_blastp.tsv",
        [
            ["ArabB|g2", "RiceP1.1", "60.0", "80", "10", "0", "1", "80", "1", "80", "1e-35", "99.0"],
        ],
    )

    proteome = tmp_path / "rice.faa"
    _write_fasta(proteome, [("RiceP1.1", "MKT"), ("RiceP2.1", "MKA")])
    expected = hashlib.sha256(proteome.read_bytes()).hexdigest()
    if not checksum_matches:
        expected = "0" * 64
    datasets = tmp_path / "datasets.yaml"
    datasets.write_text(yaml.safe_dump({
        "assemblies": [{
            "group": "rice", "accession": "GCF_001433935.1", "taxid": 39947,
            "required_data_files": {"protein": {"sha256": expected}},
        }]
    }))
    reference = tmp_path / "orthodb_reference.tsv"
    _write_tsv(reference, ["gene_id", "family_id"], [["ArabA", "g1"], ["ArabB", "g2"]])
    config = tmp_path / "reactr.yaml"
    config.write_text(yaml.safe_dump({
        "assembly_accessions": {"base": "GCF_000001735.4", "target": "GCF_001433935.1"},
        "thresholds": {"blast": {
            "target_evalue": 1e-10, "target_min_identity": 15.0,
            "target_max_hits_per_query": 5, "target_max_target_seqs": 1000,
        }},
    }))
    return work, proteome, reference, config, datasets


def test_extracts_unique_family_protein_predictions_and_collapses_hsps(tmp_path):
    work, proteome, reference, config, datasets = _build_fixture(tmp_path)
    result_dir = tmp_path / "results"
    exit_code = extract(work, proteome, reference, config, datasets, result_dir)
    summary = json.loads((result_dir / "prediction_extraction_summary.json").read_text())

    assert exit_code == 0
    assert summary["query_families"] == 2
    assert summary["blast_hsp_rows"] == 4
    assert summary["unique_family_protein_predictions"] == 3
    assert summary["prediction_mapping_status_counts"] == {
        "exact_unique_accession_match": 3
    }
    assert summary["rice_proteome_checksum"]["matches_frozen_dataset_manifest"] is True

    with (result_dir / "actual_reactr_predictions.tsv").open() as handle:
        predictions = list(csv.DictReader(handle, delimiter="\t"))
    assert len(predictions) == 3
    p1_g1 = next(row for row in predictions if row["prediction_id"] == "g1::RiceP1.1")
    p1_g2 = next(row for row in predictions if row["prediction_id"] == "g2::RiceP1.1")
    assert p1_g1["hsp_count"] == "2"
    assert p1_g2["hsp_count"] == "1"
    assert p1_g1["source_query"] == "ArabA"
    assert p1_g2["source_query"] == "ArabB"

    with (result_dir / "prediction_ncbi_mapping.tsv").open() as handle:
        mappings = list(csv.DictReader(handle, delimiter="\t"))
    assert len(mappings) == 3
    assert {row["ncbi_protein_accession"] for row in mappings} == {"RiceP1.1", "RiceP2.1"}


def test_fails_closed_when_archived_proteome_differs_from_frozen_manifest(tmp_path):
    work, proteome, reference, config, datasets = _build_fixture(tmp_path, checksum_matches=False)
    output_dir = tmp_path / "results"
    exit_code = extract(work, proteome, reference, config, datasets, output_dir)
    summary = json.loads((output_dir / "prediction_extraction_summary.json").read_text())
    assert exit_code == 3
    assert summary["rice_proteome_checksum"]["matches_frozen_dataset_manifest"] is False
    with (output_dir / "prediction_ncbi_mapping.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert rows
    assert {row["mapping_status"] for row in rows} == {"reference_proteome_checksum_mismatch"}
    assert all(not row["ncbi_protein_accession"] for row in rows)


def test_preserves_missing_and_invalid_target_hit_outputs_as_exceptions(tmp_path):
    work, proteome, reference, config, datasets = _build_fixture(tmp_path)
    missing_path = work / "output" / "family_g2" / "blast" / "target_blastp.tsv"
    missing_path.unlink()
    result_dir = tmp_path / "results"
    exit_code = extract(work, proteome, reference, config, datasets, result_dir)
    summary = json.loads((result_dir / "prediction_extraction_summary.json").read_text())
    assert exit_code == 2
    assert summary["missing_blast_outputs"] == 1
    with (result_dir / "prediction_extraction_exceptions.tsv").open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    assert any(row["category"] == "missing_blast_output" for row in rows)



def test_rejects_query_from_another_family(tmp_path):
    work, proteome, reference, config, datasets = _build_fixture(tmp_path)
    blast = work / "output" / "family_g1" / "blast" / "target_blastp.tsv"
    text = blast.read_text()
    blast.write_text(text.replace("ArabA|g1", "ArabB|g2"))
    output_dir = tmp_path / "results"
    exit_code = extract(work, proteome, reference, config, datasets, output_dir)
    summary = json.loads((output_dir / "prediction_extraction_summary.json").read_text())

    assert exit_code == 0
    assert summary["prediction_mapping_status_counts"] == {
        "query_family_mismatch": 2,
        "exact_unique_accession_match": 1,
    }
    with (output_dir / "prediction_ncbi_mapping.tsv").open() as handle:
        mappings = list(csv.DictReader(handle, delimiter="\\t"))
    invalid = [row for row in mappings if row["mapping_status"] == "query_family_mismatch"]
    assert len(invalid) == 2
    assert all(not row["ncbi_protein_accession"] for row in invalid)
