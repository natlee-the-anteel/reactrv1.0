"""Lightweight, explicitly heuristic gene-model QC and design-status helpers."""
from __future__ import annotations

import json
from collections import defaultdict
from pathlib import Path
from typing import Any

from Bio import SeqIO


def gene_model_qc(gff_path: str | Path, cds_fasta: str | Path) -> dict[str, Any]:
    """Return auditable GFF/CDS checks; findings are flags, not annotations."""
    features: dict[str, dict[str, Any]] = {}
    children: dict[str, list[dict[str, Any]]] = defaultdict(list)
    anomalies: list[dict[str, str]] = []
    with open(gff_path, encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9:
                anomalies.append({"check": "gff_columns", "feature": str(line_no),
                                  "detail": "Expected 9 tab-separated GFF3 columns"})
                continue
            seqid, _, kind, start, end, _, strand, phase, attrs = fields
            try:
                lo, hi = int(start), int(end)
                if lo < 1 or hi < lo:
                    raise ValueError
            except ValueError:
                anomalies.append({"check": "feature_coordinates", "feature": str(line_no),
                                  "detail": "Invalid 1-based inclusive coordinates"})
                continue
            attr_map = {}
            for item in attrs.split(";"):
                if "=" in item:
                    key, value = item.split("=", 1)
                    attr_map[key] = value
            fid = attr_map.get("ID", f"line:{line_no}")
            row = {"id": fid, "type": kind, "seqid": seqid, "start": lo,
                   "end": hi, "strand": strand, "phase": phase}
            features[fid] = row
            for parent in attr_map.get("Parent", "").split(","):
                if parent:
                    children[parent].append(row)

    for parent, rows in children.items():
        ordered = sorted(rows, key=lambda x: x["start"])
        for left, right in zip(ordered, ordered[1:]):
            if left["seqid"] != right["seqid"] or left["strand"] != right["strand"]:
                anomalies.append({"check": "exon_intron_consistency", "feature": parent,
                                  "detail": "Child features span contigs or strands"})
            if right["start"] <= left["end"]:
                anomalies.append({"check": "exon_overlap", "feature": parent,
                                  "detail": f"Overlapping child intervals: {left['id']} and {right['id']}"})
        if parent not in features:
            anomalies.append({"check": "missing_parent", "feature": parent,
                              "detail": "Child Parent ID is absent from this GFF3 file"})

    sequence_checks = []
    for record in SeqIO.parse(str(cds_fasta), "fasta"):
        seq = str(record.seq).upper().replace("U", "T")
        complete_codons = len(seq) >= 3 and len(seq) % 3 == 0
        internal_stops = []
        if complete_codons:
            internal_stops = [i // 3 + 1 for i in range(0, len(seq) - 3, 3)
                              if seq[i:i + 3] in {"TAA", "TAG", "TGA"}]
        sequence_checks.append({
            "sequence_id": record.id,
            "length_nt": len(seq),
            "length_multiple_of_three": len(seq) % 3 == 0,
            "start_codon_present": seq[:3] == "ATG" if len(seq) >= 3 else False,
            "terminal_stop_present": seq[-3:] in {"TAA", "TAG", "TGA"} if len(seq) >= 3 else False,
            "internal_stop_codon_positions": internal_stops,
            "limitations": ["ATG is a heuristic start-codon check; alternative biological starts may apply",
                            "CDS FASTA completeness and annotation provenance are not independently established"],
        })
    return {
        "schema_version": "1.0.0",
        "report_type": "gene_model_qc",
        "interpretation": "Heuristic flags only; this report is not biological validation.",
        "gff_feature_count": len(features),
        "gff_anomalies": anomalies,
        "sequence_checks": sequence_checks,
        "checks_not_assessed": ["intron sequence composition", "splice-site motifs",
                                "transcript completeness beyond supplied CDS", "experimental function"],
    }


def write_gene_model_qc(gff_path: str | Path, cds_fasta: str | Path,
                        output_path: str | Path) -> None:
    report = gene_model_qc(gff_path, cds_fasta)
    destination = Path(output_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def add_design_status(path: str | Path, status_path: str | Path, design_type: str) -> None:
    """Write a sidecar that labels generated design output without changing tool data."""
    payload = {
        "schema_version": "1.0.0",
        "design_type": design_type,
        "status": "in_silico_prediction",
        "experimentally_validated": False,
        "interpretation": "Computational candidate output only; checks do not establish wet-lab efficacy.",
        "output_file": Path(path).name,
    }
    destination = Path(status_path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
