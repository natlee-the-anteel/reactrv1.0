"""Lightweight, explicitly heuristic gene-model QC and design-status helpers."""
from __future__ import annotations

import json
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

from Bio import SeqIO


def gene_model_qc(gff_path: str | Path, cds_fasta: str | Path) -> dict[str, Any]:
    """Return auditable GFF/CDS checks; findings are flags, not annotations.

    Exon geometry checks compare exon features only, grouped by their explicit
    GFF3 Parent. CDS, mRNA, gene, and other overlapping feature types are not
    treated as overlapping exons: those overlaps are expected in hierarchical
    GFF3 annotations.
    """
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
                   "end": hi, "strand": strand, "phase": phase,
                   "line_number": line_no}
            features[fid] = row
            for parent in attr_map.get("Parent", "").split(","):
                if parent:
                    children[parent].append(row)

    for parent, rows in children.items():
        if parent not in features:
            anomalies.append({"check": "missing_parent", "feature": parent,
                              "detail": "Child Parent ID is absent from this GFF3 file"})

        # Multiple transcript isoforms can overlap each other under a gene.
        # Compare only exon siblings belonging to the same explicit Parent.
        exons = [row for row in rows if row["type"].lower() == "exon"]
        if not exons:
            continue

        seqids = {row["seqid"] for row in exons}
        strands = {row["strand"] for row in exons}
        if len(seqids) > 1 or len(strands) > 1:
            anomalies.append({
                "check": "exon_intron_consistency",
                "feature": parent,
                "detail": "Exon features for one parent span contigs or strands",
            })

        # Sweep sorted exon intervals and report every overlapping sibling pair.
        # Comparing only adjacent rows misses nested intervals.
        ordered = sorted(exons, key=lambda row: (row["seqid"], row["start"],
                                                  row["end"], row["line_number"]))
        active: list[dict[str, Any]] = []
        active_seqid: str | None = None
        for current in ordered:
            if active_seqid != current["seqid"]:
                active = []
                active_seqid = current["seqid"]
            active = [previous for previous in active
                      if previous["end"] >= current["start"]]
            for previous in active:
                if previous["strand"] == current["strand"]:
                    anomalies.append({
                        "check": "exon_overlap",
                        "feature": parent,
                        "detail": (
                            f"Overlapping exon intervals: {previous['id']} "
                            f"(line {previous['line_number']}) and {current['id']} "
                            f"(line {current['line_number']})"
                        ),
                    })
            active.append(current)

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
    anomaly_counts = Counter(row["check"] for row in anomalies)
    return {
        "schema_version": "1.1.0",
        "report_type": "gene_model_qc",
        "interpretation": "Heuristic flags only; this report is not biological validation.",
        "gff_check_method": (
            "Exon overlap and exon geometry checks compare only exon features "
            "sharing the same explicit Parent. Overlaps between gene, mRNA, CDS, "
            "and exon feature types are not counted as exon overlaps."
        ),
        "gff_feature_count": len(features),
        "gff_anomaly_counts": dict(sorted(anomaly_counts.items())),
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
