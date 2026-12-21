#!/usr/bin/env python3
"""Independent sequence and GFF3 mapping checks against pinned reference tables.

Reports agreement with supplied references; it does not establish biological truth.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
from pathlib import Path

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from species_id_map import IdentifierMap


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current = None
    for line_no, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            current = line[1:].split()[0]
            if not current or current in records:
                raise ValueError(f"{path}:{line_no}: empty or duplicate FASTA ID")
            records[current] = []
        elif current is None:
            raise ValueError(f"{path}:{line_no}: sequence before FASTA header")
        else:
            records[current].append(line.upper())
    return {key: "".join(parts) for key, parts in records.items()}


def read_table(path: Path, required: set[str]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"{path}: required columns: {sorted(required)}")
        return [{k: (v or "").strip() for k, v in row.items()} for row in reader]


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def compare_sequences(predicted: dict[str, str], reference: dict[str, str], kind: str,
                      aliases: dict[str, str]) -> tuple[dict, list[dict]]:
    pred = {aliases.get(k, k): v.upper().replace("U", "T") if kind != "protein"
            else v.upper() for k, v in predicted.items()}
    ref = {aliases.get(k, k): v.upper().replace("U", "T") if kind != "protein"
           else v.upper() for k, v in reference.items()}
    rows = []
    reasons = {}
    for identifier in sorted(set(pred) | set(ref)):
        if identifier not in pred:
            reason = "missing_prediction"
        elif identifier not in ref:
            reason = "missing_reference"
        elif len(pred[identifier]) != len(ref[identifier]):
            reason = "length_mismatch"
        elif pred[identifier] != ref[identifier]:
            reason = "sequence_mismatch"
        else:
            reason = "exact_match"
        reasons[reason] = reasons.get(reason, 0) + 1
        rows.append({"id": identifier, "status": reason,
                     "predicted_length": len(pred[identifier]) if identifier in pred else None,
                     "reference_length": len(ref[identifier]) if identifier in ref else None})
    total = len(set(pred) | set(ref))
    exact = reasons.get("exact_match", 0)
    return {"records_compared": total, "exact_matches": exact,
            "exact_match_rate": exact / total if total else None, "categories": reasons}, rows


def translation_qc(cds_records: dict[str, str], reference_proteins: dict[str, str],
                   partial_ids: set[str] | None = None) -> list[dict]:
    partial_ids = partial_ids or set()
    rows = []
    for identifier, sequence in sorted(cds_records.items()):
        translated = str(Seq(sequence).translate(to_stop=False))
        internal_stops = translated[:-1].count("*")
        terminal_stop = translated.endswith("*")
        expected = reference_proteins.get(identifier)
        rows.append({
            "id": identifier, "cds_length": len(sequence),
            "frame_remainder": len(sequence) % 3,
            "internal_stop_codons": internal_stops,
            "terminal_stop_present": terminal_stop,
            "terminal_completeness_assessable": expected is not None and identifier not in partial_ids,
            "reference_protein_exact_after_terminal_stop_removal":
                (translated[:-1] if terminal_stop else translated) == expected if expected is not None else None,
            "status": ("frame_issue" if len(sequence) % 3 else
                       "internal_stop" if internal_stops else
                       "reference_protein_mismatch" if expected is not None and
                       (translated[:-1] if terminal_stop else translated) != expected else "ok"),
        })
    return rows
