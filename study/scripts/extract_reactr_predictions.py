#!/usr/bin/env python3
"""Extract auditable rice-side predictions from one archived REACTR study run.

The extractor consumes the actual per-family target BLASTP tables and the exact
rice proteome staged by the full run. It never creates predictions from reference
membership and never performs fuzzy identifier matching.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from Bio import SeqIO
import yaml

UNIQUE_MAPPING_STATUS = "exact_unique_accession_match"
BLAST_COLUMNS = 12


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_query_reference(path: Path) -> dict[str, str]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not {"gene_id", "family_id"}.issubset(reader.fieldnames):
            raise ValueError(f"{path}: expected gene_id and family_id columns")
        rows: dict[str, str] = {}
        for row in reader:
            family = (row.get("family_id") or "").strip()
            gene = (row.get("gene_id") or "").strip()
            if not family or not gene:
                raise ValueError(f"{path}: empty query-reference family or gene ID")
            if family in rows:
                raise ValueError(f"{path}: duplicate query family {family!r}")
            rows[family] = gene
    if not rows:
        raise ValueError(f"{path}: query reference contains no rows")
    return rows


def read_dataset_protein_sha256(path: Path) -> str:
    manifest = yaml.safe_load(path.read_text(encoding="utf-8"))
    assemblies = [row for row in manifest.get("assemblies", []) if row.get("group") == "rice"]
    if len(assemblies) != 1:
        raise ValueError(f"{path}: expected exactly one rice assembly record")
    record = assemblies[0]
    if record.get("accession") != "GCF_001433935.1" or record.get("taxid") != 39947:
        raise ValueError(f"{path}: rice assembly does not match the pinned target")
    protein = (record.get("required_data_files") or {}).get("protein") or {}
    expected = str(protein.get("sha256") or "")
    if len(expected) != 64:
        raise ValueError(f"{path}: missing 64-character rice protein SHA-256")
    return expected.lower()


def protein_id_counts(path: Path) -> Counter[str]:
    counts: Counter[str] = Counter()
    for record in SeqIO.parse(str(path), "fasta"):
        counts[record.id] += 1
    if not counts:
        raise ValueError(f"{path}: target proteome contains no FASTA records")
    return counts


def parse_blast_row(line: str, path: Path, line_number: int) -> dict[str, Any]:
    fields = line.rstrip("\r\n").split("\t")
    if len(fields) != BLAST_COLUMNS:
        raise ValueError(
            f"{path}:{line_number}: expected {BLAST_COLUMNS} BLAST outfmt-6 fields, got {len(fields)}"
        )
    try:
        return {
            "query_id": fields[0],
            "subject_id": fields[1],
            "percent_identity": float(fields[2]),
            "alignment_length": int(fields[3]),
            "mismatches": int(fields[4]),
            "gap_openings": int(fields[5]),
            "query_start": int(fields[6]),
            "query_end": int(fields[7]),
            "subject_start": int(fields[8]),
            "subject_end": int(fields[9]),
            "evalue": float(fields[10]),
            "bit_score": float(fields[11]),
            "raw_blast_line": line.rstrip("\r\n"),
        }
    except ValueError as exc:
        raise ValueError(f"{path}:{line_number}: invalid numeric BLAST field") from exc


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(key for row in rows for key in row))
    if not columns:
        columns = ["status"]
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def extract(
    work_dir: Path,
    target_proteome: Path,
    query_reference: Path,
    study_config: Path,
    dataset_manifest: Path,
    output_dir: Path,
) -> dict[str, Any]:
    work_dir = work_dir.resolve()
    target_proteome = target_proteome.resolve()
    query_reference = query_reference.resolve()
    study_config = study_config.resolve()
    dataset_manifest = dataset_manifest.resolve()

    query_by_family = read_query_reference(query_reference)
    config = yaml.safe_load(study_config.read_text(encoding="utf-8"))
    blast_config = config.get("thresholds", {}).get("blast", {})
    required_parameters = (
        "target_evalue", "target_min_identity",
        "target_max_hits_per_query", "target_max_target_seqs",
    )
    missing_parameters = [key for key in required_parameters if key not in blast_config]
    if missing_parameters:
        raise ValueError("Study config lacks BLAST parameters: " + ", ".join(missing_parameters))

    expected_protein_sha = read_dataset_protein_sha256(dataset_manifest)
    observed_protein_sha = sha256(target_proteome)
    protein_checksum_matches = observed_protein_sha == expected_protein_sha
    target_ids = protein_id_counts(target_proteome)

    predictions: list[dict[str, Any]] = []
    mappings: list[dict[str, str]] = []
    hsps: list[dict[str, Any]] = []
    exceptions: list[dict[str, Any]] = []
    per_family: list[dict[str, Any]] = []
    source_files: dict[str, dict[str, Any]] = {}

    for family_id, expected_query_accession in sorted(query_by_family.items()):
        relative = Path("output") / f"family_{family_id}" / "blast" / "target_blastp.tsv"
        blast_path = work_dir / relative
        if not blast_path.is_file():
            exceptions.append({
                "category": "missing_blast_output",
                "family_id": family_id,
                "workflow_output": relative.as_posix(),
                "detail": "The archived run inventory does not contain this family target-BLAST table.",
            })
            per_family.append({"family_id": family_id, "blast_hsps": 0, "unique_predicted_proteins": 0,
                               "status": "missing_output"})
            continue

        source_files[relative.as_posix()] = {
            "bytes": blast_path.stat().st_size,
            "sha256": sha256(blast_path),
        }
        source_hits: dict[str, list[dict[str, Any]]] = defaultdict(list)
        parsed_rows = 0
        with blast_path.open(encoding="utf-8") as handle:
            for line_number, raw in enumerate(handle, 1):
                if not raw.strip() or raw.startswith("#"):
                    continue
                hit = parse_blast_row(raw, blast_path, line_number)
                parsed_rows += 1
                qid = hit["query_id"]
                expected_query_id = f"{expected_query_accession}|{family_id}"
                if qid != expected_query_id:
                    exceptions.append({
                        "category": "query_family_mismatch",
                        "family_id": family_id,
                        "workflow_output": relative.as_posix(),
                        "line_number": line_number,
                        "identifier": qid,
                        "detail": f"Expected exact frozen query ID {expected_query_id!r}.",
                    })
                if hit["evalue"] > float(blast_config["target_evalue"]):
                    exceptions.append({
                        "category": "hit_exceeds_pinned_evalue",
                        "family_id": family_id,
                        "workflow_output": relative.as_posix(),
                        "line_number": line_number,
                        "identifier": hit["subject_id"],
                        "detail": f"E-value {hit['evalue']} exceeds pinned threshold {blast_config['target_evalue']}.",
                    })
                if hit["percent_identity"] < float(blast_config["target_min_identity"]):
                    exceptions.append({
                        "category": "hit_below_pinned_identity",
                        "family_id": family_id,
                        "workflow_output": relative.as_posix(),
                        "line_number": line_number,
                        "identifier": hit["subject_id"],
                        "detail": f"Identity {hit['percent_identity']} is below pinned threshold {blast_config['target_min_identity']}.",
                    })
                hsps.append({
                    "family_id": family_id,
                    "source_query_id": qid,
                    "workflow_output": relative.as_posix(),
                    **hit,
                })
                source_hits[hit["subject_id"]].append(hit)

        if parsed_rows == 0:
            per_family.append({"family_id": family_id, "blast_hsps": 0,
                               "unique_predicted_proteins": 0, "status": "no_target_hits"})
            continue

        if len(source_hits) > int(blast_config["target_max_hits_per_query"]):
            exceptions.append({
                "category": "unique_hit_limit_exceeded",
                "family_id": family_id,
                "workflow_output": relative.as_posix(),
                "detail": (
                    f"{len(source_hits)} unique target proteins exceed pinned limit "
                    f"{blast_config['target_max_hits_per_query']}."
                ),
            })

        family_prediction_count = 0
        for subject_id, hit_rows in sorted(source_hits.items()):
            # Multiple HSP rows for the same subject protein are one prediction,
            # not duplicated genes. Preserve every HSP separately above.
            best = sorted(hit_rows, key=lambda row: (row["evalue"], -row["bit_score"],
                                                       -row["alignment_length"]))[0]
            query_ids = {row["query_id"] for row in hit_rows}
            source_query = expected_query_accession if query_ids == {
                f"{expected_query_accession}|{family_id}"
            } else sorted(query_ids)[0]
            prediction_id = f"{family_id}::{subject_id}"

            if query_ids != {f"{expected_query_accession}|{family_id}"}:
                mapping_status = "query_family_mismatch"
                mapping_reason = (
                    "One or more archived BLAST query identifiers do not exactly match "
                    "the frozen Arabidopsis representative assigned to this family."
                )
            elif not protein_checksum_matches:
                mapping_status = "reference_proteome_checksum_mismatch"
                mapping_reason = (
                    "Archived run target proteome SHA-256 does not match the frozen NCBI rice protein file."
                )
            elif target_ids[subject_id] == 0:
                mapping_status = "unmatched"
                mapping_reason = "Subject identifier is absent from the checksum-verified target proteome."
            elif target_ids[subject_id] > 1:
                mapping_status = "ambiguous"
                mapping_reason = "Subject identifier occurs more than once in the target proteome FASTA."
            else:
                mapping_status = UNIQUE_MAPPING_STATUS
                mapping_reason = "Exact case-sensitive BLAST subject accession occurs once in the checksum-verified NCBI proteome."

            predictions.append({
                "prediction_id": prediction_id,
                "family_id": family_id,
                "source_query": source_query,
                "workflow_output": relative.as_posix(),
                "parameters_json": json.dumps({
                    "program": "blastp",
                    "target_evalue": blast_config["target_evalue"],
                    "target_min_identity": blast_config["target_min_identity"],
                    "target_max_hits_per_query": blast_config["target_max_hits_per_query"],
                    "target_max_target_seqs": blast_config["target_max_target_seqs"],
                    "cores": 4,
                    "query_id": source_query,
                    "query_id_in_blast": sorted(query_ids),
                }, sort_keys=True, separators=(",", ":")),
                "subject_accession": subject_id,
                "hsp_count": len(hit_rows),
                "best_percent_identity": best["percent_identity"],
                "best_evalue": best["evalue"],
                "best_bit_score": best["bit_score"],
            })
            mappings.append({
                "prediction_id": prediction_id,
                "ncbi_protein_accession": subject_id if mapping_status == UNIQUE_MAPPING_STATUS else "",
                "mapping_status": mapping_status,
                "mapping_reason": mapping_reason,
            })
            family_prediction_count += 1

        per_family.append({
            "family_id": family_id,
            "expected_query_accession": expected_query_accession,
            "blast_hsps": parsed_rows,
            "unique_predicted_proteins": family_prediction_count,
            "status": "completed" if source_hits else "no_target_hits",
        })

    missing_outputs = sum(row["category"] == "missing_blast_output" for row in exceptions)
    summary = {
        "schema_version": "1.0.0",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "interpretation": (
            "Predictions are unique rice protein subjects reported by the archived per-family "
            "BLASTP target-search output after the pinned identity/E-value/top-hit filters. "
            "This is a computational reference-concordance analysis, not biological ground truth."
        ),
        "assemblies": config.get("assembly_accessions", {}),
        "query_families": len(query_by_family),
        "families_with_blast_outputs": len(query_by_family) - missing_outputs,
        "missing_blast_outputs": missing_outputs,
        "blast_hsp_rows": len(hsps),
        "unique_family_protein_predictions": len(predictions),
        "prediction_mapping_rows": len(mappings),
        "prediction_mapping_status_counts": dict(sorted(Counter(row["mapping_status"] for row in mappings).items())),
        "prediction_extraction_exception_counts": dict(sorted(Counter(row["category"] for row in exceptions).items())),
        "rice_proteome_checksum": {
            "expected_sha256": expected_protein_sha,
            "observed_sha256": observed_protein_sha,
            "matches_frozen_dataset_manifest": protein_checksum_matches,
        },
        "inputs": {
            str(query_reference): {"bytes": query_reference.stat().st_size, "sha256": sha256(query_reference)},
            str(study_config): {"bytes": study_config.stat().st_size, "sha256": sha256(study_config)},
            str(dataset_manifest): {"bytes": dataset_manifest.stat().st_size, "sha256": sha256(dataset_manifest)},
            str(target_proteome): {"bytes": target_proteome.stat().st_size, "sha256": observed_protein_sha},
            "target_blast_tables": source_files,
        },
        "per_family": per_family,
    }

    output_dir.mkdir(parents=True, exist_ok=True)
    write_tsv(output_dir / "actual_reactr_predictions.tsv", predictions)
    write_tsv(output_dir / "prediction_ncbi_mapping.tsv", mappings)
    write_tsv(output_dir / "prediction_extraction_hsps.tsv", hsps)
    write_tsv(output_dir / "prediction_extraction_exceptions.tsv", exceptions)
    (output_dir / "prediction_extraction_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))

    if missing_outputs:
        return 2
    if not protein_checksum_matches:
        return 3
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work-dir", type=Path, required=True,
                        help="Archived Snakemake work directory containing output/")
    parser.add_argument("--target-proteome", type=Path, required=True)
    parser.add_argument("--query-reference", type=Path, required=True)
    parser.add_argument("--study-config", type=Path, required=True)
    parser.add_argument("--dataset-manifest", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("study/results/orthology"))
    args = parser.parse_args()
    required = [args.work_dir, args.target_proteome, args.query_reference,
                args.study_config, args.dataset_manifest]
    missing = [str(path) for path in required if not path.exists()]
    if missing:
        parser.error("required archived/frozen inputs are missing: " + ", ".join(missing))
    return extract(*required, args.output_dir)


if __name__ == "__main__":
    raise SystemExit(main())
