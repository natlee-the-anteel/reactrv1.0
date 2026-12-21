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
from urllib.parse import unquote

from Bio.Seq import Seq

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from species_id_map import IdentifierMap, protein_ids_from_gff_attributes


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


def normalize(records: dict[str, str], kind: str, aliases: dict[str, str]) -> dict[str, str]:
    normalized = {}
    for identifier, sequence in records.items():
        canonical = aliases.get(identifier, identifier)
        value = sequence.upper().replace("U", "T") if kind != "protein" else sequence.upper()
        if canonical in normalized:
            raise ValueError(f"multiple FASTA IDs normalize to {canonical!r}")
        normalized[canonical] = value
    return normalized


def compare_sequences(predicted: dict[str, str], reference: dict[str, str], kind: str,
                      aliases: dict[str, str]) -> tuple[dict, list[dict]]:
    pred = normalize(predicted, kind, aliases)
    ref = normalize(reference, kind, aliases)
    rows = []
    reasons: dict[str, int] = {}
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
            "terminal_completeness_status": (
                "not_assessed_partial_model" if identifier in partial_ids else
                "terminal_stop_present" if terminal_stop else
                "terminal_stop_missing" if expected is not None else "not_assessed_no_reference"
            ),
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
        transcript_parents: dict[str, set[str]] = {}
        protein_pairs: dict[str, set[tuple[str, str]]] = {}
        features = []
        for line_no, raw in enumerate(gff3.read_text(encoding="utf-8").splitlines(), 1):
            if not raw or raw.startswith("#"):
                continue
            fields = raw.split("\t")
            if len(fields) != 9:
                raise ValueError(f"{gff3}:{line_no}: expected 9 GFF3 columns")
            attrs = {}
            for token in fields[8].split(";"):
                if "=" in token:
                    key, value = token.split("=", 1)
                    attrs[unquote(key)] = unquote(value)
            features.append((fields[2].lower(), attrs))
        gene_ids = {attrs["ID"] for feature_type, attrs in features
                    if feature_type == "gene" and attrs.get("ID")}
        for feature_type, attrs in features:
            if feature_type in {"mrna", "transcript", "ncrna", "lncrna", "rrna", "trna",
                                "snrna", "snorna", "scrna", "mirna", "pseudogenic_transcript"}:
                if attrs.get("ID"):
                    transcript_parents[attrs["ID"]] = set(filter(None, attrs.get("Parent", "").split(",")))
        for feature_type, attrs in features:
            if feature_type != "cds":
                continue
            parents = set(filter(None, attrs.get("Parent", "").split(",")))
            proteins = set(protein_ids_from_gff_attributes(attrs))
            for transcript in parents:
                for protein in proteins:
                    for gene in transcript_parents.get(transcript, set()):
                        if gene in gene_ids:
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


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predicted-cds", type=Path, required=True)
    parser.add_argument("--reference-cds", type=Path, required=True)
    parser.add_argument("--reference-cds-sha256", required=True)
    parser.add_argument("--predicted-transcripts", type=Path)
    parser.add_argument("--reference-transcripts", type=Path)
    parser.add_argument("--reference-transcripts-sha256")
    parser.add_argument("--predicted-proteins", type=Path)
    parser.add_argument("--reference-proteins", type=Path)
    parser.add_argument("--reference-proteins-sha256")
    parser.add_argument("--aliases", type=Path, help="TSV columns alias and canonical_id")
    parser.add_argument("--partial-model-ids", default="",
                        help="Comma-separated IDs whose terminal completeness cannot be assessed")
    parser.add_argument("--gff3", type=Path)
    parser.add_argument("--expected-mappings", type=Path,
                        help="TSV columns protein_id, transcript_id, gene_id")
    parser.add_argument("--expected-mappings-sha256")
    parser.add_argument("--id-map", type=Path, help="Serialized reversible species ID map")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    try:
        if digest(args.reference_cds).lower() != args.reference_cds_sha256.lower():
            raise ValueError("reference CDS checksum mismatch")
        if bool(args.predicted_transcripts) != bool(args.reference_transcripts):
            raise ValueError("predicted and reference transcripts must be supplied together")
        if args.reference_transcripts:
            if not args.reference_transcripts_sha256:
                raise ValueError("--reference-transcripts-sha256 is required with transcript FASTA")
            if digest(args.reference_transcripts).lower() != args.reference_transcripts_sha256.lower():
                raise ValueError("reference transcript checksum mismatch")
        if bool(args.predicted_proteins) != bool(args.reference_proteins):
            raise ValueError("predicted and reference proteins must be supplied together")
        if args.reference_proteins:
            if not args.reference_proteins_sha256:
                raise ValueError("--reference-proteins-sha256 is required with protein FASTA")
            if digest(args.reference_proteins).lower() != args.reference_proteins_sha256.lower():
                raise ValueError("reference protein checksum mismatch")
        aliases = {}
        if args.aliases:
            for row in read_table(args.aliases, {"alias", "canonical_id"}):
                alias, canonical = row["alias"], row["canonical_id"]
                if not alias or not canonical:
                    raise ValueError("alias table contains an empty ID")
                if alias in aliases and aliases[alias] != canonical:
                    raise ValueError(f"conflicting alias: {alias}")
                aliases[alias] = canonical
        pred_cds, ref_cds = read_fasta(args.predicted_cds), read_fasta(args.reference_cds)
        cds_metrics, cds_rows = compare_sequences(pred_cds, ref_cds, "cds", aliases)
        report = {
            "schema_version": "1.0.0",
            "interpretation": "Exact agreement with the supplied versioned reference is not proof of biological validity.",
            "sequence_comparisons": {"cds": cds_metrics},
            "translation_qc": translation_qc(
                normalize(pred_cds, "cds", aliases),
                normalize(read_fasta(args.reference_proteins), "protein", aliases)
                if args.reference_proteins else {},
                {aliases.get(item, item) for item in filter(None, args.partial_model_ids.split(","))},
            ),
            "inputs": {
                "reference_cds": str(args.reference_cds),
                "reference_cds_sha256": digest(args.reference_cds),
                "reference_transcripts_sha256": digest(args.reference_transcripts) if args.reference_transcripts else None,
                "reference_proteins_sha256": digest(args.reference_proteins) if args.reference_proteins else None,
                "aliases": str(args.aliases) if args.aliases else None,
                "gff3_sha256": digest(args.gff3) if args.gff3 else None,
                "expected_mappings_sha256": digest(args.expected_mappings) if args.expected_mappings else None,
                "id_map_sha256": digest(args.id_map) if args.id_map else None,
                "partial_model_ids": sorted({aliases.get(item, item) for item in filter(None, args.partial_model_ids.split(","))}),
            },
        }
        exceptions = [{"kind": "cds", **row} for row in cds_rows if row["status"] != "exact_match"]
        exceptions.extend(
            {"kind": "translation", **row}
            for row in report["translation_qc"] if row["status"] != "ok"
        )
        if args.predicted_transcripts:
            pred_tx, ref_tx = read_fasta(args.predicted_transcripts), read_fasta(args.reference_transcripts)
            metrics, rows = compare_sequences(pred_tx, ref_tx, "transcript", aliases)
            report["sequence_comparisons"]["transcript"] = metrics
            exceptions.extend({"kind": "transcript", **row} for row in rows if row["status"] != "exact_match")
        if args.predicted_proteins:
            pred_prot, ref_prot = read_fasta(args.predicted_proteins), read_fasta(args.reference_proteins)
            metrics, rows = compare_sequences(pred_prot, ref_prot, "protein", aliases)
            report["sequence_comparisons"]["protein"] = metrics
            exceptions.extend({"kind": "protein", **row} for row in rows if row["status"] != "exact_match")
        if bool(args.gff3) != bool(args.expected_mappings):
            raise ValueError("--gff3 and --expected-mappings must be supplied together")
        if args.expected_mappings:
            if not args.expected_mappings_sha256:
                raise ValueError("--expected-mappings-sha256 is required with expected mappings")
            if digest(args.expected_mappings).lower() != args.expected_mappings_sha256.lower():
                raise ValueError("expected mapping reference checksum mismatch")
        if args.gff3 or args.id_map:
            mapping_metrics, mapping_rows = mapping_check(args.gff3, args.expected_mappings, args.id_map)
            report["mapping"] = mapping_metrics
            exceptions.extend({"kind": "mapping", **row} for row in mapping_rows)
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
        has_sequence_exceptions = any(x.get("status") not in (None, "exact_match") for x in exceptions)
        has_mapping_exceptions = report.get("mapping", {}).get("exception_count", 0) > 0
        return 1 if has_sequence_exceptions or has_mapping_exceptions else 0
    except (OSError, ValueError, KeyError) as exc:
        print(f"sequence reference validation failed: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
