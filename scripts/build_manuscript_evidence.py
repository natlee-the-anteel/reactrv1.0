#!/usr/bin/env python3
"""Build a claim-safe evidence inventory from REACTR validation outputs."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

def read_json(path: Path):
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)

def collect(args):
    records = []
    if args.validation:
        data = read_json(args.validation)
        records.append({
            "evidence_type": "software_validation",
            "source": str(args.validation),
            "status": data.get("overall_status", "UNKNOWN"),
            "commit": (data.get("repository") or {}).get("commit", ""),
            "details": json.dumps(data.get("counts", {}), sort_keys=True),
        })
    else:
        records.append({"evidence_type": "software_validation", "source": "", "status": "NOT PROVIDED", "commit": "", "details": "No validation report supplied"})
    if args.benchmark_jsonl:
        with args.benchmark_jsonl.open(encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                item = json.loads(line)
                records.append({
                    "evidence_type": "performance",
                    "source": f"{args.benchmark_jsonl}:{line_number}",
                    "status": "PASS" if item.get("exit_status") == 0 else "FAIL",
                    "commit": item.get("workflow_revision", ""),
                    "details": json.dumps({k: item.get(k) for k in ("workload", "replicate", "wall_seconds", "cpu_hours", "peak_rss_mib", "disk_bytes", "job_count", "exit_status")}, sort_keys=True),
                })
    else:
        records.append({"evidence_type": "performance", "source": "", "status": "NOT PROVIDED", "commit": "", "details": "No benchmark JSONL supplied"})
    for kind, path in (("reference_comparison", args.reference_comparison), ("sequence_validation", args.sequence_validation)):
        if path:
            data = read_json(path)
            records.append({
                "evidence_type": kind,
                "source": str(path),
                "status": data.get("status", data.get("overall_status", "REVIEW REQUIRED")),
                "commit": data.get("workflow_revision", data.get("commit", "")),
                "details": json.dumps(data, sort_keys=True),
            })
        else:
            records.append({"evidence_type": kind, "source": "", "status": "NOT PROVIDED", "commit": "", "details": f"No {kind.replace('_', ' ')} JSON supplied"})
    return records

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--validation", type=Path)
    parser.add_argument("--benchmark-jsonl", type=Path)
    parser.add_argument("--reference-comparison", type=Path)
    parser.add_argument("--sequence-validation", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    for name in ("validation", "benchmark_jsonl", "reference_comparison", "sequence_validation"):
        path = getattr(args, name)
        if path is not None and not path.is_file():
            parser.error(f"{name.replace('_', '-')} file does not exist: {path}")
    rows = collect(args)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.output_dir / "evidence_inventory.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=("evidence_type", "source", "status", "commit", "details"))
        writer.writeheader()
        writer.writerows(rows)
    md_path = args.output_dir / "evidence_inventory.md"
    lines = ["# Generated REACTR evidence inventory", "", "This inventory reflects only the files supplied to the builder. NOT PROVIDED is not a pass or a zero.", "", "| Evidence | Status | Source | Commit |", "|---|---|---|---|"]
    for row in rows:
        clean = lambda value: str(value).replace("|", "\\|").replace("\n", " ")
        lines.append(f"| {clean(row['evidence_type'])} | {clean(row['status'])} | {clean(row['source'])} | {clean(row['commit'])} |")
    lines += ["", "## Raw details", ""]
    for row in rows:
        lines += [f"### {row['evidence_type']}", "", f"- Status: {row['status']}", f"- Source: {row['source'] or 'NOT PROVIDED'}", f"- Details: {row['details']}", ""]
    md_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {csv_path} and {md_path}")

if __name__ == "__main__":
    main()
