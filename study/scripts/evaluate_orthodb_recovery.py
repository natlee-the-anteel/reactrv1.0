#!/usr/bin/env python3
"""Evaluate rice gene-family recovery against frozen OrthoDB v11 groups.

Input prediction rows must be extracted from actual REACTR workflow outputs.
This program does not run REACTR, infer mappings, tune thresholds, or repair IDs.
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

PREDICTION_COLUMNS = {"prediction_id", "family_id", "source_query",
                      "workflow_output", "parameters_json"}
MAPPING_COLUMNS = {"prediction_id", "ncbi_protein_accession", "mapping_status"}
REFERENCE_COLUMNS = {"group_id", "orthodb_gene_id", "taxid",
                     "ncbi_protein_accession", "mapping_status"}
GROUP_COLUMNS = {"group_id", "qualifies", "exclusion_reason"}
RICE_TAXID = "39947"
UNIQUE_REFERENCE_MAPPING_STATUS = "complete_unique_sequence_match"
UNIQUE_PREDICTION_MAPPING_STATUS = "exact_unique_accession_match"


def digest(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_tsv(path: Path, required: set[str]) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            missing = sorted(required - set(reader.fieldnames or []))
            raise ValueError(f"{path}: missing required columns: {', '.join(missing)}")
        return [{key: (value or "").strip() for key, value in row.items()}
                for row in reader]


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def scores(tp: int, fp: int, fn: int) -> dict[str, float | int | None]:
    precision = tp / (tp + fp) if tp + fp else None
    recall = tp / (tp + fn) if tp + fn else None
    f1 = (2 * precision * recall / (precision + recall)
          if precision is not None and recall is not None and precision + recall else
          0.0 if precision == 0 or recall == 0 else None)
    return {"tp": tp, "fp": fp, "fn": fn, "precision": precision,
            "recall": recall, "f1": f1}


def evaluate(predictions_path: Path, mapping_path: Path, reference_map_path: Path,
             groups_path: Path, query_reference_path: Path) -> dict[str, Any]:
    predictions = read_tsv(predictions_path, PREDICTION_COLUMNS)
    mapping_rows = read_tsv(mapping_path, MAPPING_COLUMNS)
    reference_rows = read_tsv(reference_map_path, REFERENCE_COLUMNS)
    group_rows = read_tsv(groups_path, GROUP_COLUMNS)
    query_rows = read_tsv(query_reference_path, {"gene_id", "family_id"})
    query_by_family: dict[str, set[str]] = defaultdict(set)
    for row in query_rows:
        if row["family_id"] and row["gene_id"]:
            query_by_family[row["family_id"]].add(row["gene_id"])

    # Only one audited, explicitly unique mapping per prediction ID is usable.
    by_prediction: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in mapping_rows:
        by_prediction[row["prediction_id"]].append(row)
    mapping: dict[str, str] = {}
    ambiguous_mapping_ids: set[str] = set()
    for ident, rows in by_prediction.items():
        valid = [r for r in rows if r["mapping_status"] == UNIQUE_PREDICTION_MAPPING_STATUS
                 and r["ncbi_protein_accession"]]
        if len(rows) == 1 and len(valid) == 1:
            mapping[ident] = valid[0]["ncbi_protein_accession"]
        else:
            ambiguous_mapping_ids.add(ident)

    group_info = {r["group_id"]: r for r in group_rows if r["group_id"]}
    reference: dict[str, set[str]] = defaultdict(set)
    reference_exceptions: list[dict[str, str]] = []
    for row in reference_rows:
        if row["taxid"] != RICE_TAXID:
            continue
        gid, accession = row["group_id"], row["ncbi_protein_accession"]
        if row["mapping_status"] != UNIQUE_REFERENCE_MAPPING_STATUS or not accession:
            reference_exceptions.append({"category": "reference_member_unmapped",
                "family_id": gid, "identifier": row["orthodb_gene_id"],
                "detail": row["mapping_status"]})
        else:
            reference[gid].add(accession)

    prediction_sets: dict[str, set[str]] = defaultdict(set)
    prediction_exceptions: list[dict[str, str]] = []
    prediction_records: list[dict[str, str]] = []
    seen_prediction_rows: Counter[str] = Counter(r["prediction_id"] for r in predictions if r["prediction_id"])
    for row in predictions:
        pid, family = row["prediction_id"], row["family_id"]
        if not all(row.get(k) for k in PREDICTION_COLUMNS):
            prediction_exceptions.append({"category": "missing_prediction_provenance",
                "family_id": family, "identifier": pid,
                "detail": "one or more required prediction/provenance fields are empty"})
            continue
        if family not in query_by_family or row["source_query"] not in query_by_family[family]:
            prediction_exceptions.append({"category": "query_family_mismatch", "family_id": family, "identifier": pid, "detail": "source_query is not the frozen Arabidopsis representative for this family"})
            continue
        if seen_prediction_rows[pid] > 1 or pid in ambiguous_mapping_ids:
            prediction_exceptions.append({"category": "duplicate_or_ambiguous_prediction_mapping",
                "family_id": family, "identifier": pid,
                "detail": "prediction ID is duplicated or has non-unique audited mapping"})
            continue
        accession = mapping.get(pid)
        if accession is None:
            prediction_exceptions.append({"category": "prediction_unmapped",
                "family_id": family, "identifier": pid,
                "detail": "no unique audited mapping to an NCBI protein accession"})
            continue
        prediction_sets[family].add(accession)
        prediction_records.append({"prediction_id": pid, "family_id": family,
            "source_query": row["source_query"], "workflow_output": row["workflow_output"],
            "parameters_json": row["parameters_json"],
            "ncbi_protein_accession": accession, "mapping_status": UNIQUE_PREDICTION_MAPPING_STATUS})

    per_group: list[dict[str, Any]] = []
    included_groups: list[str] = []
    excluded_groups: list[dict[str, str]] = []
    all_groups = sorted(set(group_info) | set(reference) | set(prediction_sets))
    for gid in all_groups:
        info = group_info.get(gid)
        ref_set, pred_set = reference.get(gid, set()), prediction_sets.get(gid, set())
        if info is None:
            excluded_groups.append({"family_id": gid, "reason": "missing_group_metadata"})
            continue
        if info["qualifies"].lower() not in {"true", "1", "yes"}:
            excluded_groups.append({"family_id": gid,
                "reason": info["exclusion_reason"] or "not_qualified_in_frozen_group_manifest"})
            continue
        if not ref_set:
            excluded_groups.append({"family_id": gid, "reason": "no_uniquely_mapped_rice_reference_members"})
            continue
        included_groups.append(gid)
        metric = scores(len(ref_set & pred_set), len(pred_set - ref_set), len(ref_set - pred_set))
        per_group.append({"family_id": gid, "reference_rice_members": len(ref_set),
            "predicted_rice_members": len(pred_set), **metric, "excluded": False})

    total_tp = sum(r["tp"] for r in per_group)
    total_fp = sum(r["fp"] for r in per_group)
    total_fn = sum(r["fn"] for r in per_group)
    micro = scores(total_tp, total_fp, total_fn)
    valid_f1 = [r["f1"] if r["f1"] is not None else 0.0 for r in per_group]
    # Undefined per-group precision (no predictions) is treated as zero for
    # macro averaging, matching the explicit zero-division convention.
    macro = {
        "precision": sum(r["precision"] if r["precision"] is not None else 0.0
                         for r in per_group) / len(per_group) if per_group else None,
        "recall": sum(r["recall"] if r["recall"] is not None else 0.0
                      for r in per_group) / len(per_group) if per_group else None,
        "f1": sum(valid_f1) / len(valid_f1) if valid_f1 else None,
        "zero_division": 0,
    }
    prediction_ids = {r["prediction_id"] for r in predictions if r["prediction_id"]}
    mapped_ids = {r["prediction_id"] for r in prediction_records}
    summary = {
        "schema_version": "1.0.0",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "interpretation": "Concordance with frozen OrthoDB v11 rice-side group membership; not biological ground truth.",
        "groups_in_frozen_manifest": len(group_info),
        "groups_evaluated": len(included_groups),
        "groups_excluded": len(excluded_groups),
        "target_minimum_groups": 10, "target_group_count": 20,
        "minimum_group_target_met": len(included_groups) >= 10,
        "micro": micro, "macro": macro,
        "prediction_rows": len(predictions), "distinct_prediction_ids": len(prediction_ids),
        "uniquely_mapped_prediction_ids": len(mapped_ids),
        "prediction_mapping_coverage": len(mapped_ids) / len(prediction_ids) if prediction_ids else None,
        "ambiguous_mapping_ids": len(ambiguous_mapping_ids),
        "unmatched_or_ambiguous_prediction_rows": len(prediction_exceptions),
        "reference_mapping_exceptions": len(reference_exceptions),
        "unmatched_prediction_families": sorted(set(prediction_sets) - set(group_info)),
        "excluded_group_ids": [r["family_id"] for r in excluded_groups],
        "input_checksums": {str(p): {"bytes": p.stat().st_size, "sha256": digest(p)}
                            for p in (predictions_path, mapping_path, reference_map_path, groups_path, query_reference_path)},
    }
    return {"summary": summary, "per_group": per_group,
            "excluded_groups": excluded_groups,
            "prediction_exceptions": prediction_exceptions,
            "reference_exceptions": reference_exceptions,
            "predictions": prediction_records}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--prediction-map", type=Path, required=True)
    parser.add_argument("--orthodb-gene-map", type=Path, required=True)
    parser.add_argument("--orthodb-groups", type=Path, required=True)
    parser.add_argument("--orthodb-reference", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("study/results/orthology"))
    args = parser.parse_args()
    paths = [args.predictions, args.prediction_map, args.orthodb_gene_map, args.orthodb_groups, args.orthodb_reference]
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        parser.error("required frozen/workflow inputs are missing: " + ", ".join(missing))
    result = evaluate(*paths)
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / "predictions.tsv", result["predictions"])
    write_tsv(out / "per_group_metrics.tsv", result["per_group"])
    write_tsv(out / "excluded_groups.tsv", result["excluded_groups"])
    write_tsv(out / "prediction_exceptions.tsv", result["prediction_exceptions"])
    write_tsv(out / "reference_exceptions.tsv", result["reference_exceptions"])
    (out / "comparison_summary.json").write_text(
        json.dumps(result["summary"], indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps(result["summary"], indent=2, sort_keys=True))
    return 0 if result["summary"]["groups_evaluated"] >= 10 else 2


if __name__ == "__main__":
    raise SystemExit(main())
