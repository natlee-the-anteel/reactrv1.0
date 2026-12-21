#!/usr/bin/env python3
"""Build a human-readable run summary from REACTR provenance manifests."""
from __future__ import annotations

import argparse
import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


def load_manifest(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("schema_version") != "1.0.0":
        raise ValueError(f"{path}: unsupported provenance schema version")
    if not isinstance(data.get("assembly"), dict) or not isinstance(data.get("inputs"), dict):
        raise ValueError(f"{path}: missing assembly or inputs metadata")
    return data


def build_report(manifests: list[tuple[Path, dict[str, Any]]]) -> tuple[str, dict[str, Any]]:
    records = []
    for path, manifest in manifests:
        assembly = manifest["assembly"]
        records.append({
            "manifest": str(path),
            "group": assembly.get("group"),
            "taxid": assembly.get("taxid"),
            "requested_accession": assembly.get("accession"),
            "resolved_accession": assembly.get("resolved_assembly_accession"),
            "generated_at": manifest.get("generated_at"),
            "input_files": manifest["inputs"],
            "download": manifest.get("download", {}),
            "software": manifest.get("software", {}),
            "databases": manifest.get("databases", {}),
            "workflow": manifest.get("workflow", {}),
        })
    metadata = {
        "report_schema_version": "1.0.0",
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "source_manifests": records,
        "performance_metrics": {
            "status": "not_recorded",
            "note": "Wall time, CPU-hours, peak memory, disk usage, and job count require run-level resource accounting; they are not inferred from assembly provenance.",
        },
    }
    lines = [
        "# REACTR run summary", "",
        f"Report generated: {metadata['generated_at']}", "",
        "This report summarizes captured provenance; it does not claim that",
        "scientific interpretation has been independently validated.", "",
        "## Assemblies and inputs", "",
    ]
    for item in records:
        accession = item["resolved_accession"] or item["requested_accession"] or "not recorded"
        lines.extend([
            f"### {item['group'] or 'assembly'}", "",
            f"- Taxonomy ID: {item['taxid'] if item['taxid'] is not None else 'not recorded'}",
            f"- Assembly accession: {accession}",
            f"- Provenance timestamp: {item['generated_at'] or 'not recorded'}",
            f"- Manifest: `{item['manifest']}`",
        ])
        for name, checksum in sorted(item["input_files"].items()):
            lines.append(
                f"- {name}: {checksum.get('bytes', 'unknown')} bytes; "
                f"SHA-256 `{checksum.get('sha256', 'not recorded')}`"
            )
        if item["software"]:
            lines.append("- Software: " + ", ".join(
                f"{key}={value}" for key, value in sorted(item["software"].items())
            ))
        lines.append("")
    lines.extend([
        "## Resource measurements", "",
        "Not recorded in assembly provenance. Capture wall time, CPU-hours, peak",
        "memory, disk usage, and job count using host/scheduler accounting as",
        "described in [benchmark methodology](../docs/benchmarks.md).", "",
    ])
    return "\n".join(lines), metadata


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", action="append", required=True, type=Path,
                        help="Provenance manifest; repeat for target and base.")
    parser.add_argument("--markdown", type=Path, default=Path("reports/run_summary.md"))
    parser.add_argument("--json", dest="json_path", type=Path,
                        default=Path("reports/run_metadata.json"))
    args = parser.parse_args()
    loaded = [(path, load_manifest(path)) for path in args.manifest]
    markdown, metadata = build_report(loaded)
    args.markdown.parent.mkdir(parents=True, exist_ok=True)
    args.json_path.parent.mkdir(parents=True, exist_ok=True)
    args.markdown.write_text(markdown + "\n", encoding="utf-8")
    args.json_path.write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n",
                              encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
