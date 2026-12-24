#!/usr/bin/env python3
"""Legacy benchmark manifest inspector.

Actual controlled measurements are run only by the nine-replicate workflow:
.github/workflows/run-study-benchmarks.yml.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys


def load_manifest(path: Path):
    payload = json.loads(path.read_text(encoding="utf-8"))
    workloads = payload.get("workloads")
    if not isinstance(workloads, list) or not workloads:
        raise ValueError("benchmark manifest must contain a non-empty workloads list")
    return payload, workloads


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--workload", action="append")
    args = parser.parse_args()

    try:
        manifest, workloads = load_manifest(args.manifest.resolve())
        selected = [row for row in workloads if not args.workload or row.get("id") in args.workload]
        if not selected or (args.workload and {row.get("id") for row in selected} != set(args.workload)):
            parser.error("Unknown workload ID")
        if args.dry_run:
            for row in selected:
                print(
                    f"{row.get('id')}\t{row.get('scale')}\t{row.get('status')}\t"
                    f"{row.get('actual_query_families', row.get('requested_query_families'))} families\t"
                    f"generator={row.get('config_generator', 'generated config required')}"
                )
            print(
                f"base={manifest.get('base', {}).get('assembly_accession', 'unspecified')} "
                f"target={manifest.get('target', {}).get('assembly_accession', 'unspecified')} "
                f"cores={manifest.get('execution', {}).get('cores', 'unspecified')} "
                f"replicates={manifest.get('execution', {}).get('replicates', 'unspecified')}"
            )
            return 0

        print(
            "Direct invocation of the legacy benchmark runner is disabled for this "
            "schema. Generate pinned workload configs with benchmarks/prepare_workloads.py "
            "and dispatch .github/workflows/run-study-benchmarks.yml after merge.",
            file=sys.stderr,
        )
        return 2
    except (OSError, ValueError, KeyError, json.JSONDecodeError) as exc:
        print(f"benchmark error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
