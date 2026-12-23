#!/usr/bin/env python3
"""Compare reconstructed CDS records with frozen NCBI references.

This is a same-assembly reconstruction/consistency check, not independent
experimental validation. All cross-file joins use explicit, one-to-one alias
rows; identifiers are never guessed from descriptions or fuzzy similarity.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import unquote

ALIAS_COLUMNS = ("prediction_id", "reference_cds_id", "reference_protein_id",
                 "reference_rna_id", "reference_gene_id")
CODON_ROWS = {
    "TTT":"F","TTC":"F","TTA":"L","TTG":"L","TCT":"S","TCC":"S","TCA":"S","TCG":"S",
    "TAT":"Y","TAC":"Y","TAA":"*","TAG":"*","TGT":"C","TGC":"C","TGA":"*","TGG":"W",
    "CTT":"L","CTC":"L","CTA":"L","CTG":"L","CCT":"P","CCC":"P","CCA":"P","CCG":"P",
    "CAT":"H","CAC":"H","CAA":"Q","CAG":"Q","CGT":"R","CGC":"R","CGA":"R","CGG":"R",
    "ATT":"I","ATC":"I","ATA":"I","ATG":"M","ACT":"T","ACC":"T","ACA":"T","ACG":"T",
    "AAT":"N","AAC":"N","AAA":"K","AAG":"K","AGT":"S","AGC":"S","AGA":"R","AGG":"R",
    "GTT":"V","GTC":"V","GTA":"V","GTG":"V","GCT":"A","GCC":"A","GCA":"A","GCG":"A",
    "GAT":"D","GAC":"D","GAA":"E","GAG":"E","GGT":"G","GGC":"G","GGA":"G","GGG":"G",
}
DNA = set("ACGTN")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fasta(path: Path) -> tuple[dict[str, str], set[str], int]:
    records: dict[str, str] = {}
    duplicates: set[str] = set()
    count = 0
    header = None
    chunks: list[str] = []
    def save() -> None:
        nonlocal count
        if header is None:
            return
        ident = header.split()[0]
        seq = "".join(chunks).upper().replace("U", "T")
        if not seq:
            raise ValueError(f"empty FASTA sequence for {ident!r} in {path}")
        count += 1
        if ident in records:
            duplicates.add(ident)
        else:
            records[ident] = seq
    with path.open(encoding="utf-8") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                save()
                header, chunks = line[1:].strip(), []
            elif header is None:
                raise ValueError(f"sequence data before first FASTA header in {path}")
            else:
                chunks.append(line)
    save()
    if not records:
        raise ValueError(f"no FASTA records in {path}")
    for ident in duplicates:
        records.pop(ident, None)
    return records, duplicates, count


OPTIONAL_ALIAS_COLUMNS = ("reference_gff_transcript_id",)

def aliases(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames is None or not set(ALIAS_COLUMNS).issubset(reader.fieldnames):
            raise ValueError("alias TSV must contain columns: " + ", ".join(ALIAS_COLUMNS))
        columns = (*ALIAS_COLUMNS, *OPTIONAL_ALIAS_COLUMNS)
        rows = [{key: (row.get(key) or "").strip() for key in columns}
                for row in reader]
    if not rows:
        raise ValueError("alias TSV contains no mapping rows")
    return rows

GFF_GENE_TYPES = {"gene", "pseudogene"}
GFF_TRANSCRIPT_TYPES = {
    "mrna", "transcript", "ncrna", "rrna", "trna", "lnc_rna",
    "pseudogenic_transcript", "primary_transcript",
}


def parse_gff3(path: Path) -> tuple[dict[str, set[str]], set[str]]:
    """Retain only gene IDs and transcript→gene Parent edges from a large GFF3.

    Exon, CDS, region and other rows are not needed for this relationship check.
    The file is still streamed and every non-comment row is checked for its
    nine-column structure, but irrelevant attributes are not materialized.
    """
    parents: dict[str, set[str]] = defaultdict(set)
    gene_identifiers: set[str] = set()
    with path.open(encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            if line_no % 500000 == 0:
                print(f"[CDS comparison] scanned {line_no:,} GFF3 rows", flush=True)
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"invalid GFF3 row at {path}:{line_no}: expected 9 columns")
            kind = fields[2].lower()
            if kind not in GFF_GENE_TYPES and kind not in GFF_TRANSCRIPT_TYPES:
                continue
            attributes: dict[str, list[str]] = {}
            for item in fields[8].split(";"):
                if "=" not in item:
                    continue
                key, value = item.split("=", 1)
                attributes[unquote(key)] = [unquote(part) for part in value.split(",")]
            identifiers = attributes.get("ID", [])
            if kind in GFF_GENE_TYPES:
                gene_identifiers.update(identifier for identifier in identifiers if identifier)
            else:
                for identifier in identifiers:
                    if identifier:
                        parents[identifier].update(
                            parent for parent in attributes.get("Parent", []) if parent
                        )
    return parents, gene_identifiers


def translate(cds: str) -> tuple[str, bool, bool]:
    frame_ok = len(cds) % 3 == 0
    protein = "".join(CODON_ROWS.get(cds[i:i+3], "X") for i in range(0, len(cds) - 2, 3))
    internal_stop = "*" in protein[:-1]
    if protein.endswith("*"):
        protein = protein[:-1]
    return protein, frame_ok, internal_stop


def compare_species(label: str, prediction_path: Path, ref_cds_path: Path,
                    ref_protein_path: Path, ref_rna_path: Path, gff_path: Path,
                    alias_path: Path) -> dict[str, Any]:
    print(f"[{label}] loading predicted/reference FASTA and alias rows", flush=True)
    pred, pred_duplicates, pred_total = fasta(prediction_path)
    ref_cds, cds_duplicates, cds_total = fasta(ref_cds_path)
    ref_protein, protein_duplicates, _ = fasta(ref_protein_path)
    ref_rna, rna_duplicates, _ = fasta(ref_rna_path)
    rows = aliases(alias_path)
    print(
        f"[{label}] indexing transcript/gene relationships from {gff_path} "
        f"({gff_path.stat().st_size:,} bytes)",
        flush=True,
    )
    gff_parents, gff_ids = parse_gff3(gff_path)
    print(f"[{label}] GFF3 relationship index ready: {len(gff_ids):,} gene IDs", flush=True)
    pred_counts = Counter(row["prediction_id"] for row in rows)
    cds_counts = Counter(row["reference_cds_id"] for row in rows if row["reference_cds_id"])
    exceptions: list[dict[str, Any]] = []
    results: list[dict[str, Any]] = []
    for ident in sorted(pred_duplicates):
        exceptions.append({"category":"duplicate_prediction_fasta_id","prediction_id":ident,"reference_cds_id":"","detail":"identifier occurs more than once in prediction FASTA"})
    for ident in sorted(cds_duplicates):
        exceptions.append({"category":"duplicate_reference_cds_fasta_id","prediction_id":"","reference_cds_id":ident,"detail":"identifier occurs more than once in reference CDS FASTA"})
    for ident in sorted(protein_duplicates):
        exceptions.append({"category":"duplicate_reference_protein_fasta_id","prediction_id":"","reference_cds_id":"","detail":ident})
    for ident in sorted(rna_duplicates):
        exceptions.append({"category":"duplicate_reference_rna_fasta_id","prediction_id":"","reference_cds_id":"","detail":ident})
    seen_pred: set[str] = set()
    seen_ref: set[str] = set()
    valid_pairs = 0

    for ident, count in pred_counts.items():
        if count > 1:
            exceptions.append({"category":"duplicate_prediction_alias","prediction_id":ident,
                               "reference_cds_id":"","detail":f"appears in {count} alias rows"})
    for ident, count in cds_counts.items():
        if count > 1:
            exceptions.append({"category":"ambiguous_reference_alias","prediction_id":"",
                               "reference_cds_id":ident,"detail":f"mapped from {count} predictions"})

    for row in rows:
        pid, rid = row["prediction_id"], row["reference_cds_id"]
        result: dict[str, Any] = {"species":label, **row, "mapping_status":"unmapped",
            "sequence_status":"not_compared", "length_difference_nt":None,
            "prediction_length_nt":None, "reference_length_nt":None,
            "frame_ok":None, "internal_stop":None, "translation_matches_reference_protein":None,
            "rna_present":None, "gene_present_in_gff3":None, "transcript_parent_gene_match":None}
        if not pid or not rid:
            result["mapping_status"] = "missing_alias"
        elif pid not in pred:
            result["mapping_status"] = "prediction_record_missing"
        elif rid not in ref_cds:
            result["mapping_status"] = "reference_cds_record_missing"
        elif pred_counts[pid] != 1 or cds_counts[rid] != 1:
            result["mapping_status"] = "ambiguous_alias"
        else:
            valid_pairs += 1
            seen_pred.add(pid); seen_ref.add(rid)
            pseq, rseq = pred[pid], ref_cds[rid]
            result["mapping_status"] = "unique_one_to_one"
            result["prediction_length_nt"], result["reference_length_nt"] = len(pseq), len(rseq)
            result["length_difference_nt"] = len(pseq) - len(rseq)
            result["sequence_status"] = "exact_match" if pseq == rseq else "mismatch"
            protein, frame_ok, internal_stop = translate(pseq)
            result["frame_ok"], result["internal_stop"] = frame_ok, internal_stop
            protein_id = row["reference_protein_id"]
            if protein_id:
                if protein_id not in ref_protein:
                    result["translation_matches_reference_protein"] = False
                    exceptions.append({"category":"reference_protein_missing","prediction_id":pid,
                                       "reference_cds_id":rid,"detail":protein_id})
                else:
                    reference_translation = ref_protein[protein_id].rstrip("*")
                    result["translation_matches_reference_protein"] = protein == reference_translation
            else:
                result["translation_matches_reference_protein"] = None
            rna_id, gene_id = row["reference_rna_id"], row["reference_gene_id"]
            result["rna_present"] = (rna_id in ref_rna) if rna_id else None
            result["gene_present_in_gff3"] = (gene_id in gff_ids) if gene_id else None
            gff_transcript_id = row.get("reference_gff_transcript_id") or rna_id
            result["transcript_parent_gene_match"] = (
                gene_id in gff_parents.get(gff_transcript_id, set())
                if gff_transcript_id and gene_id else None)
            if result["sequence_status"] != "exact_match":
                exceptions.append({"category":"cds_sequence_mismatch","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":f"length_difference_nt={len(pseq)-len(rseq)}"})
            if not frame_ok:
                exceptions.append({"category":"cds_length_not_divisible_by_three","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":f"length_nt={len(pseq)}"})
            if internal_stop:
                exceptions.append({"category":"internal_stop_codon","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":"translated prediction contains an internal stop"})
            if result["translation_matches_reference_protein"] is False:
                exceptions.append({"category":"translation_protein_mismatch","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":protein_id})
            if result["rna_present"] is False:
                exceptions.append({"category":"reference_rna_missing","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":rna_id})
            if result["gene_present_in_gff3"] is False:
                exceptions.append({"category":"reference_gene_missing_from_gff3","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":gene_id})
            if result["transcript_parent_gene_match"] is False:
                exceptions.append({"category":"transcript_gene_relationship_mismatch","prediction_id":pid,
                                   "reference_cds_id":rid,"detail":f"{rna_id} -> {gene_id}"})
        results.append(result)

    for pid in sorted(set(pred) - seen_pred):
        exceptions.append({"category":"unmapped_prediction_record","prediction_id":pid,
                           "reference_cds_id":"","detail":"no unique one-to-one alias mapping"})
    for rid in sorted(set(ref_cds) - seen_ref):
        exceptions.append({"category":"unmapped_reference_cds_record","prediction_id":"",
                           "reference_cds_id":rid,"detail":"no unique one-to-one alias mapping"})

    exact = sum(r["sequence_status"] == "exact_match" for r in results)
    mismatch = sum(r["sequence_status"] == "mismatch" for r in results)
    mapped = sum(r["mapping_status"] == "unique_one_to_one" for r in results)
    summary = {
        "species": label, "prediction_records": pred_total, "reference_cds_records": cds_total,
        "prediction_unique_identifiers": len(pred), "reference_cds_unique_identifiers": len(ref_cds),
        "duplicate_prediction_fasta_identifiers": len(pred_duplicates),
        "duplicate_reference_cds_fasta_identifiers": len(cds_duplicates),
        "alias_rows": len(rows), "unique_one_to_one_mappings": mapped,
        "exact_sequence_matches": exact, "sequence_mismatches": mismatch,
        "prediction_records_unmapped": len(set(pred)-seen_pred) + len(pred_duplicates),
        "reference_cds_records_unmapped": len(set(ref_cds)-seen_ref) + len(cds_duplicates),
        "mapping_coverage_of_predictions": mapped / pred_total if pred_total else None,
        "mapping_coverage_of_reference_cds": mapped / cds_total if cds_total else None,
        "exact_match_rate_among_mapped": exact / mapped if mapped else None,
        "frame_failures_among_mapped": sum(r["frame_ok"] is False for r in results),
        "internal_stop_records_among_mapped": sum(r["internal_stop"] is True for r in results),
        "translation_protein_mismatches": sum(r["translation_matches_reference_protein"] is False for r in results),
        "rna_missing": sum(r["rna_present"] is False for r in results),
        "gene_missing_from_gff3": sum(r["gene_present_in_gff3"] is False for r in results),
        "transcript_gene_relationship_mismatches": sum(r["transcript_parent_gene_match"] is False for r in results),
        "duplicate_or_ambiguous_alias_rows": sum(pred_counts[x] > 1 for x in pred_counts) + sum(cds_counts[x] > 1 for x in cds_counts),
        "exception_count": len(exceptions),
    }
    return {"summary":summary,"records":results,"exceptions":exceptions,
            "inputs":{str(p):{"bytes":p.stat().st_size,"sha256":sha256(p)}
                      for p in (prediction_path,ref_cds_path,ref_protein_path,ref_rna_path,gff_path,alias_path)}}


def write_tsv(path: Path, rows: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    columns = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("arabidopsis","rice"), required=True)
    parser.add_argument("--predicted-cds", type=Path, required=True)
    parser.add_argument("--reference-cds", type=Path, required=True)
    parser.add_argument("--reference-proteins", type=Path, required=True)
    parser.add_argument("--reference-rna", type=Path, required=True)
    parser.add_argument("--reference-gff3", type=Path, required=True)
    parser.add_argument("--aliases", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("study/results/sequence"))
    parser.add_argument(
        "--allow-exceptions",
        action="store_true",
        help="Return zero after writing complete reports even when record-level exceptions are present.",
    )
    args = parser.parse_args(argv)
    inputs = [args.predicted_cds,args.reference_cds,args.reference_proteins,args.reference_rna,args.reference_gff3,args.aliases]
    missing = [str(p) for p in inputs if not p.is_file()]
    if missing:
        parser.error("required frozen inputs do not exist: " + ", ".join(missing))
    result = compare_species(args.species,*inputs)
    out = args.output_dir
    out.mkdir(parents=True,exist_ok=True)
    prefix = args.species
    write_tsv(out/f"{prefix}_records.tsv",result["records"])
    write_tsv(out/f"{prefix}_exceptions.tsv",result["exceptions"])
    summary = {"schema_version":"1.0.0","created_at_utc":datetime.now(timezone.utc).isoformat(),
      "study_interpretation":"Same-assembly reconstruction/consistency check against NCBI annotation; not independent experimental validation or proof of biological correctness.",
      **result["summary"],"inputs":result["inputs"]}
    (out/f"{prefix}_summary.json").write_text(json.dumps(summary,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    other = "rice" if prefix == "arabidopsis" else "arabidopsis"
    other_path = out/f"{other}_summary.json"
    if other_path.is_file():
        other_summary = json.loads(other_path.read_text(encoding="utf-8"))
        species_summaries = [summary, other_summary]
        additive = ("prediction_records","reference_cds_records","unique_one_to_one_mappings",
            "exact_sequence_matches","sequence_mismatches","prediction_records_unmapped",
            "reference_cds_records_unmapped","frame_failures_among_mapped",
            "internal_stop_records_among_mapped","translation_protein_mismatches","rna_missing",
            "gene_missing_from_gff3","transcript_gene_relationship_mismatches","duplicate_or_ambiguous_alias_rows","exception_count")
        aggregate = {key:sum(item.get(key,0) for item in species_summaries) for key in additive}
        aggregate.update({
            "schema_version":"1.0.0",
            "species_included":sorted(item["species"] for item in species_summaries),
            "mapping_coverage_of_predictions": aggregate["unique_one_to_one_mappings"] / aggregate["prediction_records"] if aggregate["prediction_records"] else None,
            "mapping_coverage_of_reference_cds": aggregate["unique_one_to_one_mappings"] / aggregate["reference_cds_records"] if aggregate["reference_cds_records"] else None,
            "exact_match_rate_among_mapped": aggregate["exact_sequence_matches"] / aggregate["unique_one_to_one_mappings"] if aggregate["unique_one_to_one_mappings"] else None,
            "interpretation":"Aggregate of species-specific same-assembly reconstruction/consistency checks; not independent experimental validation."
        })
        (out/"aggregate_summary.json").write_text(json.dumps(aggregate,indent=2,sort_keys=True)+"\n",encoding="utf-8")
    print(json.dumps(result["summary"],indent=2,sort_keys=True))
    return 0 if args.allow_exceptions or not result["exceptions"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
