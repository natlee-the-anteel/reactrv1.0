#!/usr/bin/env python3
"""Render the OrthoDB per-group F1 publication figure from archived TSV metrics."""
from __future__ import annotations
import argparse
import csv
import html
from pathlib import Path

def render(metrics_path: Path, output_path: Path) -> None:
    with metrics_path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\\t"))
    if len(rows) != 20:
        raise ValueError(f"Expected 20 evaluated groups, found {len(rows)}")
    parsed = []
    for row in rows:
        value = float(row["f1"])
        if not 0.0 <= value <= 1.0:
            raise ValueError(f"F1 outside [0,1] for {row.get('family_id')}")
        parsed.append((row["family_id"], value))
    width, left, right, top, row_height, bottom = 1040, 190, 70, 72, 25, 86
    plot_width = width - left - right
    axis_y = top + len(parsed) * row_height
    height = axis_y + bottom
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="100%" height="100%" fill="#ffffff"/>',
        '<text x="520" y="32" text-anchor="middle" font-family="Arial,sans-serif" font-size="20" font-weight="bold">OrthoDB v11 pilot concordance by family</text>',
        '<text x="520" y="54" text-anchor="middle" font-family="Arial,sans-serif" font-size="12">Rice-side precision/recall F1; 20 lexicographically selected qualifying groups</text>'
    ]
    for tick in range(5):
        value = tick / 4
        x = left + value * plot_width
        parts.append(f'<line x1="{x:.1f}" y1="{top-4}" x2="{x:.1f}" y2="{axis_y}" stroke="#dedede"/>')
        parts.append(f'<text x="{x:.1f}" y="{axis_y+22}" text-anchor="middle" font-family="Arial,sans-serif" font-size="11">{value:.2f}</text>')
    for index, (family_id, f1) in enumerate(parsed):
        y = top + index * row_height
        bar = f1 * plot_width
        parts.append(f'<text x="{left-12}" y="{y+15}" text-anchor="end" font-family="Arial,sans-serif" font-size="10">{html.escape(family_id)}</text>')
        parts.append(f'<rect x="{left}" y="{y+3}" width="{bar:.2f}" height="17" fill="#3d7699"/>')
        label_x = min(left + bar + 7, width - right - 2)
        anchor = "start" if label_x < width - right - 38 else "end"
        parts.append(f'<text x="{label_x:.1f}" y="{y+16}" text-anchor="{anchor}" font-family="Arial,sans-serif" font-size="10">{f1:.2f}</text>')
    parts += [
        f'<line x1="{left}" y1="{top-4}" x2="{left}" y2="{axis_y}" stroke="#333"/>',
        f'<line x1="{left}" y1="{axis_y}" x2="{width-right}" y2="{axis_y}" stroke="#333"/>',
        f'<text x="{width/2}" y="{height-18}" text-anchor="middle" font-family="Arial,sans-serif" font-size="12">Per-family F1 score (0–1)</text>',
        '</svg>'
    ]
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text("\\n".join(parts) + "\\n", encoding="utf-8")

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--per-group-metrics", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if not args.per_group_metrics.is_file():
        parser.error(f"per-group metrics file not found: {args.per_group_metrics}")
    output = args.output_dir / "orthodb_per_group_f1.svg"
    render(args.per_group_metrics, output)
    print(f"Wrote {output}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
