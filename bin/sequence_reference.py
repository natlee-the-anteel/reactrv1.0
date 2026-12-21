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
from species_id_map import gff3_hierarchy, IdentifierMap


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


def translation_qc(cds_records: dict[str, str], reference_proteins: dict[str, str]) -> list[dict]:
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
            "terminal_completeness_assessable": expected is not None,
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
    exceptions: list[dict] = []
    counts = {"unmapped": 0, "multiply_mapped": 0, "conflicting": 0}
    if gff3 and expected_path:
        protein_to_gene, protein_to_transcript, transcript_to_genes = gff3_hierarchy(gff3)
        expected = read_table(expected_path, {"protein_id", "transcript_id", "gene_id"})
        for row in expected:
            pid, tid, gid = row["protein_id"], row["transcript_id"], row["gene_id"]
            actual_gene = protein_to_gene.get(pid)
            actual_tx = protein_to_transcript.get(pid)
            reason = None
            if not actual_gene or not actual_tx:
                reason = "unmapped"
            elif actual_gene != gid or actual_tx != tid:
                reason = "conflicting"
            if reason:
                counts[reason] += 1
                exceptions.append({"id": pid, "expected_transcript": tid,
                                   "observed_transcript": actual_tx or "",
                                   "expected_gene": gid, "observed_gene": actual_gene or "",
                                   "reason": reason})
        for tid, genes in sorted(transcript_to_genes.items()):
            if len(set(genes)) > 1:
                counts["multiply_mapped"] += 1
                exceptions.append({"id": tid, "reason": "multiply_mapped",
                                   "observed_gene": ",".join(sorted(set(genes)))})
    if id_map_path:
        id_map = IdentifierMap.read(id_map_path)
        # A serialized map is valid only if each row can be restored to its source tuple.
        for transformed in sorted(id_map._reverse):
            try:
                species, kind, original = id_map.restore(transformed)
                if id_map.get(species, kind, original) != transformed:
                    raise ValueError("non-reversible identifier")
            except (KeyError, ValueError) as exc:
                counts["conflicting"] += 1
                exceptions.append({"id": transformed, "reason": "conflicting", "detail": str(exc)})
    return {"counts": counts, "exception_count": len(exceptions)}, exceptions


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predicted-cds", type=Path, required=True)
    parser.add_argument("--reference-cds", type=Path, required=True)
    parser.add_argument("--reference-cds-sha256", required=True)
    parser.add_argument("--predicted-proteins", type=Path)
    parser.add_argument("--reference-proteins", type=Path)
    parser.add_argument("--reference-proteins-sha256")
    parser.add_argument("--aliases", type=Path, help="TSV columns alias and canonical_id")
    parser.add_argument("--gff3", type=Path)
    parser.add_argument("--expected-mappings", type=Path, help="TSV columns protein_id, transcript_id, gene_id")
    parser.add_argument("--id-map", type=Path, help="Serialized reversible species ID map")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if digest(args.reference_cds).lower() != args.reference_cds_sha256.lower():
            raise ValueError("reference CDS checksum mismatch")
        if bool(args.predicted_proteins) != bool(args.reference_proteins):
            raise ValueError("predicted and reference proteins must be supplied together")
        if args.reference_proteins and not args.reference_proteins_sha256:
            raise ValueError("--reference-proteins-sha256 is required with protein FASTA")
        if args.reference_proteins and digest(args.reference_proteins).lower() != args.reference_proteins_sha256.lower():
            raise ValueError("reference protein checksum mismatch")
        aliases = {}
        if args.aliases:
            for row in read_table(args.aliases, {"alias", "canonical_id"}):
                if row["alias"] in aliases and aliases[row["alias"]] != row["canonical_id"]:
                    raise ValueError(f"conflicting alias: {row['alias']}")
                aliases[row["alias"]] = row["canonical_id"]
        pred_cds, ref_cds = read_fasta(args.predicted_cds), read_fasta(args.reference_cds)
        cds_metrics, cds_exceptions = compare_sequences(pred_cds, ref_cds, "cds", aliases)
        report = {"schema_version": "1.0.0", "interpretation":
                  "Exact agreement with the supplied versioned reference is not proof of biological validity.",
                  "sequence_comparisons": {"cds": cds_metrics},
                  "translation_qc": translation_qc(pred_cds, read_fasta(args.reference_proteins))
                  if args.reference_proteins else [],
                  "inputs": {"reference_cds": str(args.reference_cds),
                             "reference_cds_sha256": digest(args.reference_cds)}}
        exceptions = [{"kind": "cds", **row} for row in cds_exceptions if row["status"] != "exact_match"]
        if args.predicted_proteins:
            pred_prot, ref_prot = read_fasta(args.predicted_proteins), read_fasta(args.reference_proteins)
            metrics, rows = compare_sequences(pred_prot, ref_prot, "protein", aliases)
            report["sequence_comparisons"]["protein"] = metrics
            exceptions.extend({"kind": "protein", **row} for row in rows if row["status"] != "exact_match")
        if args.gff3 or args.expected_mappings or args.id_map:
            if bool(args.gff3) != bool(args.expected_mappings):
                raise ValueError("--gff3 and --expected-mappings must be supplied together")
            mapping_metrics, mapping_exceptions = mapping_check(args.gff3, args.expected_mappings, args.id_map)
            report["mapping"] = mapping_metrics
            exceptions.extend({"kind": "mapping", **row} for row in mapping_exceptions)
        report["exception_count"] = len(exceptions)
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        with args.output.with_suffix(".exceptions.tsv").open("w", encoding="utf-8", newline="") as handle:
            fields = ["kind", "id", "status", "reason", "expected_transcript",
                      "observed_transcript", "expected_gene", "observed_gene",
                      "predicted_length", "reference_length", "detail"]
            writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(exceptions)
        print(json.dumps({"output": str(args.output), "exception_count": len(exceptions),
                          "sequence_comparisons": report["sequence_comparisons"]}, sort_keys=True))
        return 1 if any(x.get("status") not in (None, "exact_match") for x in exceptions) or
            report.get("mapping", {}).get("exception_count", 0) else 0
    except (OSError, ValueError, KeyError) as exc:
        print(f"sequence reference validation failed: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
