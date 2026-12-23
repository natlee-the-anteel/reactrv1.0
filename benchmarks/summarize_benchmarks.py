#!/usr/bin/env python3
"""Regenerate raw tables, replicate summaries, and SVG plots from benchmark JSON records."""
from __future__ import annotations

import argparse
import csv
import json
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Any

EXPECTED_WORKLOADS = ("small", "medium", "large")
EXPECTED_REPLICATES = (1, 2, 3)
METRICS = {
    "wall_seconds": ("Wall time (seconds)", "seconds"),
    "cpu_hours_observed": ("Observed CPU time (hours)", "CPU hours"),
    "peak_aggregate_rss_mib_sampled": ("Sampled peak aggregate RSS (MiB)", "MiB"),
    "output_bytes": ("Workflow output footprint (bytes)", "bytes"),
    "work_directory_bytes": ("Whole work directory footprint (bytes)", "bytes"),
    "scheduled_steps": ("Snakemake scheduled steps", "jobs"),
}


def load_records(root: Path) -> list[dict[str, Any]]:
    records = []
    seen = set()
    for path in sorted(root.rglob("benchmark-record.json")):
        payload = json.loads(path.read_text(encoding="utf-8"))
        payload["_record_file"] = str(path.relative_to(root))
        key = (payload.get("workload_id"), payload.get("replicate"))
        if key in seen:
            raise ValueError(f"Duplicate benchmark record for {key}: {path}")
        seen.add(key)
        records.append(payload)
    return records


def metric_value(record: dict[str, Any], metric: str) -> float | int | None:
    if metric == "output_bytes":
        return (record.get("disk_footprint") or {}).get("output_directory", {}).get("bytes")
    if metric == "work_directory_bytes":
        return (record.get("disk_footprint") or {}).get("entire_work_directory", {}).get("bytes")
    if metric == "scheduled_steps":
        return (record.get("job_counts") or {}).get("scheduled_steps")
    value = record.get(metric)
    return value if isinstance(value, (int, float)) else None


def summarize(records: list[dict[str, Any]]) -> dict[str, Any]:
    groups: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for record in records:
        workload = str(record.get("workload_id") or "unknown")
        groups[workload].append(record)

    summaries = []
    for workload in EXPECTED_WORKLOADS:
        rows = groups.get(workload, [])
        by_replicate = {int(row["replicate"]): row for row in rows if row.get("replicate") is not None}
        successful = [
            by_replicate[replicate] for replicate in EXPECTED_REPLICATES
            if replicate in by_replicate
            and by_replicate[replicate].get("status") == "completed"
            and by_replicate[replicate].get("exit_status") == 0
        ]
        item: dict[str, Any] = {
            "workload_id": workload,
            "requested_query_families": rows[0].get("requested_query_families") if rows else None,
            "actual_query_families": rows[0].get("actual_query_families") if rows else None,
            "expected_replicates": len(EXPECTED_REPLICATES),
            "records_received": len(rows),
            "successful_replicates": len(successful),
            "failed_or_incomplete_replicates": len(rows) - len(successful),
            "missing_replicate_numbers": [n for n in EXPECTED_REPLICATES if n not in by_replicate],
            "replicate_statuses": {
                str(n): (
                    {"status": by_replicate[n].get("status"),
                     "exit_status": by_replicate[n].get("exit_status")}
                    if n in by_replicate else {"status": "missing", "exit_status": None}
                )
                for n in EXPECTED_REPLICATES
            },
            "all_three_replicates_successful": len(successful) == len(EXPECTED_REPLICATES),
            "metrics": {},
        }
        for metric in METRICS:
            values = [
                value for row in successful
                if (value := metric_value(row, metric)) is not None
            ]
            item["metrics"][metric] = {
                "median": statistics.median(values) if len(values) == len(EXPECTED_REPLICATES) else None,
                "minimum": min(values) if values else None,
                "maximum": max(values) if values else None,
                "replicates_with_metric": len(values),
                "median_requires_all_three_successful_replicates": True,
            }
        item["measurement_status"] = (
            "complete" if item["all_three_replicates_successful"] else
            "partial" if rows else "not_run"
        )
        summaries.append(item)

    completed = all(item["all_three_replicates_successful"] for item in summaries)
    return {
        "schema_version": "1.0.0",
        "status": "complete" if completed else "incomplete",
        "expected_workloads": list(EXPECTED_WORKLOADS),
        "expected_replicates_per_workload": len(EXPECTED_REPLICATES),
        "records_received": len(records),
        "successful_records": sum(
            row.get("status") == "completed" and row.get("exit_status") == 0 for row in records
        ),
        "failed_or_incomplete_records": sum(
            not (row.get("status") == "completed" and row.get("exit_status") == 0) for row in records
        ),
        "interpretation": (
            "Summaries are generated exclusively from recorded replicate JSON. A workload median is "
            "reported only when all three predeclared replicates completed successfully and contain "
            "that metric. Failed, missing, and incomplete replicates remain visible in raw records."
        ),
        "limitations": [
            "Peak aggregate RSS and process-tree CPU are sampled every 200 ms; shorter-lived processes may be missed.",
            "Disk footprint is measured recursively after the run and is not a continuous peak-disk measurement.",
            "Replicates use the staged frozen run inputs, prebuilt Conda environments and external asset cache; staging and setup are outside the timed interval.",
            "The OrthoDB families are a deterministic lexicographic pilot subset, not a random or exhaustive sample.",
        ],
        "workloads": summaries,
    }


def _svg_plot(summary: dict[str, Any], metric: str, path: Path) -> None:
    values = []
    for item in summary["workloads"]:
        data = item["metrics"][metric]
        if data["median"] is not None:
            values.append((item["workload_id"], float(data["minimum"]),
                           float(data["median"]), float(data["maximum"])))

    width, height = 840, 460
    left, right, top, bottom = 100, 70, 70, 90
    plot_width = width - left - right
    plot_height = height - top - bottom
    max_value = max((row[3] for row in values), default=1.0)
    if max_value <= 0:
        max_value = 1.0
    scale_max = max_value * 1.15
    positions = [left + (i + 0.5) * plot_width / 3 for i in range(3)]
    elements = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect x="0" y="0" width="100%" height="100%" fill="white"/>',
        f'<text x="{width/2}" y="34" text-anchor="middle" font-family="Arial" font-size="19">{METRICS[metric][0]}</text>',
        f'<line x1="{left}" y1="{top+plot_height}" x2="{width-right}" y2="{top+plot_height}" stroke="#333"/>',
        f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+plot_height}" stroke="#333"/>',
    ]
    for tick in range(5):
        y_value = scale_max * tick / 4
        y = top + plot_height - (y_value / scale_max) * plot_height
        elements.append(f'<line x1="{left}" y1="{y:.1f}" x2="{width-right}" y2="{y:.1f}" stroke="#ddd"/>')
        elements.append(f'<text x="{left-12}" y="{y+5:.1f}" text-anchor="end" font-family="Arial" font-size="12">{y_value:.3g}</text>')
    by_id = {row[0]: row[1:] for row in values}
    for workload, x in zip(EXPECTED_WORKLOADS, positions):
        elements.append(f'<text x="{x:.1f}" y="{top+plot_height+32}" text-anchor="middle" font-family="Arial" font-size="14">{workload}</text>')
        if workload not in by_id:
            elements.append(f'<text x="{x:.1f}" y="{top+plot_height/2:.1f}" text-anchor="middle" font-family="Arial" font-size="12" fill="#777">incomplete</text>')
            continue
        minimum, median, maximum = by_id[workload]
        y_min = top + plot_height - (minimum / scale_max) * plot_height
        y_med = top + plot_height - (median / scale_max) * plot_height
        y_max = top + plot_height - (maximum / scale_max) * plot_height
        elements.append(f'<line x1="{x:.1f}" y1="{y_min:.1f}" x2="{x:.1f}" y2="{y_max:.1f}" stroke="#222" stroke-width="2"/>')
        elements.append(f'<line x1="{x-9:.1f}" y1="{y_min:.1f}" x2="{x+9:.1f}" y2="{y_min:.1f}" stroke="#222" stroke-width="2"/>')
        elements.append(f'<line x1="{x-9:.1f}" y1="{y_max:.1f}" x2="{x+9:.1f}" y2="{y_max:.1f}" stroke="#222" stroke-width="2"/>')
        elements.append(f'<circle cx="{x:.1f}" cy="{y_med:.1f}" r="7" fill="#2673a6"/>')
        elements.append(f'<text x="{x+14:.1f}" y="{y_med-10:.1f}" font-family="Arial" font-size="12">{median:.3g}</text>')
    elements.append(f'<text x="{width/2}" y="{height-18}" text-anchor="middle" font-family="Arial" font-size="12">Workload size (family count); dot=median, whiskers=min–max</text>')
    elements.append("</svg>")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(elements) + "\n", encoding="utf-8")


def write_outputs(records: list[dict[str, Any]], output_dir: Path) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    ordered_fields = [
        "workload_id", "replicate", "status", "exit_status",
        "requested_query_families", "actual_query_families",
        "base_accession", "target_accession", "cores",
        "wall_seconds", "cpu_seconds_observed", "cpu_hours_observed",
        "peak_aggregate_rss_mib_sampled", "process_sampling_interval_ms",
        "scheduled_steps", "completed_steps", "output_bytes", "work_directory_bytes",
        "repo_commit", "stage_source_commit", "_record_file",
    ]
    raw_csv = output_dir / "benchmark-raw.csv"
    with raw_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=ordered_fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for record in records:
            row = dict(record)
            row["scheduled_steps"] = metric_value(record, "scheduled_steps")
            row["completed_steps"] = (record.get("job_counts") or {}).get("completed_steps")
            row["output_bytes"] = metric_value(record, "output_bytes")
            row["work_directory_bytes"] = metric_value(record, "work_directory_bytes")
            writer.writerow(row)

    (output_dir / "benchmark-raw.jsonl").write_text(
        "".join(json.dumps(row, sort_keys=True) + "\n" for row in records),
        encoding="utf-8",
    )
    summary = summarize(records)
    (output_dir / "benchmark-summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    summary_fields = [
        "workload_id", "requested_query_families", "actual_query_families",
        "expected_replicates", "records_received", "successful_replicates",
        "failed_or_incomplete_replicates", "measurement_status",
    ]
    for metric in METRICS:
        summary_fields.extend([
            f"{metric}_median", f"{metric}_minimum", f"{metric}_maximum",
            f"{metric}_replicates_with_metric",
        ])
    with (output_dir / "benchmark-summary.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=summary_fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for item in summary["workloads"]:
            row = {key: item.get(key) for key in summary_fields}
            for metric, data in item["metrics"].items():
                row[f"{metric}_median"] = data["median"]
                row[f"{metric}_minimum"] = data["minimum"]
                row[f"{metric}_maximum"] = data["maximum"]
                row[f"{metric}_replicates_with_metric"] = data["replicates_with_metric"]
            writer.writerow(row)

    plots = output_dir / "plots"
    for metric in METRICS:
        _svg_plot(summary, metric, plots / f"{metric}.svg")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    records = load_records(args.records_dir)
    summary = write_outputs(records, args.output_dir)
    print(json.dumps({
        "status": summary["status"],
        "records_received": summary["records_received"],
        "successful_records": summary["successful_records"],
        "failed_or_incomplete_records": summary["failed_or_incomplete_records"],
        "workloads": [
            {
                "workload_id": row["workload_id"],
                "successful_replicates": row["successful_replicates"],
                "measurement_status": row["measurement_status"],
            }
            for row in summary["workloads"]
        ],
    }, indent=2))
    return 0 if summary["status"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
