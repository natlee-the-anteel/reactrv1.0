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


def translation_qc(cds_records: dict[str, str], reference_proteins: dict[str, str],\n                   partial_ids: set[str] | None = None) -> list[dict]:\n    partial_ids = partial_ids or set()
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


def mapping_check(gff3: Path | None, expected_path: Path | None,
                  id_map_path: Path | None) -> tuple[dict, list[dict]]:
    from urllib.parse import unquote

    exceptions: list[dict] = []
    counts = {"unmapped": 0, "multiply_mapped": 0, "conflicting": 0}
    if gff3 and expected_path:
        genes = set()
        transcript_parents: dict[str, set[str]] = {}
        protein_pairs: dict[str, set[tuple[str, str]]] = {}
        features = []
        for line_no, raw in enumerate(gff3.read_text(encoding="utf-8").splitlines(), 1):
            if not raw or raw.startswith("#"):
                continue
            fields = raw.split("\\t")
            if len(fields) != 9:
                raise ValueError(f"{gff3}:{line_no}: expected 9 GFF3 columns")
            attrs = {}
            for token in fields[8].split(";"):
                if "=" in token:
                    key, value = token.split("=", 1)
                    attrs[unquote(key)] = unquote(value)
            features.append((fields[2].lower(), attrs))
            if fields[2].lower() == "gene" and attrs.get("ID"):
                genes.add(attrs["ID"])
        for feature_type, attrs in features:
            if feature_type in {"mrna", "transcript", "ncrna", "lncrna", "rrna", "trna",
                                "snrna", "snorna", "scrna", "mirna", "pseudogenic_transcript"}:
                if attrs.get("ID"):
                    transcript_parents[attrs["ID"]] = set(filter(None, attrs.get("Parent", "").split(",")))
        for feature_type, attrs in features:
            if feature_type != "cds":
                continue
            parents = set(filter(None, attrs.get("Parent", "").split(",")))
            proteins = set(filter(None, attrs.get("protein_id", attrs.get("proteinId", "")).split(",")))
            for transcript in parents:
                for protein in proteins:
                    for gene in transcript_parents.get(transcript, set()):
                        protein_pairs.setdefault(protein, set()).add((transcript, gene))
        expected = read_table(expected_path, {"protein_id", "transcript_id", "gene_id"})
        for row in expected:
            pid, tid, gid = row["protein_id"], row["transcript_id"], row["gene_id"]
            pairs = protein_pairs.get(pid, set())
            reason = None
            if not pairs:
                reason = "unmapped"
            elif len(pairs) > 1:
                reason = "multiply_mapped"
            elif next(iter(pairs)) != (tid, gid):
                reason = "conflicting"
            if reason:
                counts[reason] += 1
                exceptions.append({"id": pid, "expected_transcript": tid,
                                   "observed_transcript": ",".join(sorted(p[0] for p in pairs)),
                                   "expected_gene": gid,
                                   "observed_gene": ",".join(sorted(p[1] for p in pairs)),
                                   "reason": reason})
    if id_map_path:
        id_map = IdentifierMap.read(id_map_path)
        for transformed in sorted(id_map._reverse):
            try:
                species, kind, original = id_map.restore(transformed)
                if id_map.get(species, kind, original) != transformed:
                    raise ValueError("non-reversible identifier")
            except (KeyError, ValueError) as exc:
                counts["conflicting"] += 1
                exceptions.append({"id": transformed, "reason": "conflicting", "detail": str(exc)})
    return {"counts": counts, "exception_count": len(exceptions)}, exceptions

