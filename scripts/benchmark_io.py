#!/usr/bin/env python3
"""Measure FASTA/GFF parsing time and peak Python memory on real fixtures.

Run from the repository root. This is a measurement harness, not an optimizer:
it records workload metadata and does not change workflow outputs. Biopython
is required only for --fasta.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
import time
import tracemalloc
from pathlib import Path


def measure(label, path, operation):
    path = Path(path)
    tracemalloc.start()
    started = time.perf_counter()
    count, digest = operation(path)
    elapsed = time.perf_counter() - started
    _, peak = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return {
        "method": label,
        "file": str(path),
        "file_bytes": path.stat().st_size,
        "records": count,
        "content_digest": digest,
        "wall_seconds": round(elapsed, 6),
        "python_peak_bytes": peak,
    }


def fasta_stream(path):
    from Bio import SeqIO
    digest, count = hashlib.sha256(), 0
    for record in SeqIO.parse(str(path), "fasta"):
        count += 1
        digest.update(record.id.encode("utf-8") + b"\\0")
        digest.update(str(record.seq).encode("ascii") + b"\\n")
    return count, digest.hexdigest()


def fasta_dictionary(path):
    from Bio import SeqIO
    records = SeqIO.to_dict(SeqIO.parse(str(path), "fasta"))
    digest = hashlib.sha256()
    for record_id in sorted(records):
        digest.update(record_id.encode("utf-8") + b"\\0")
        digest.update(str(records[record_id].seq).encode("ascii") + b"\\n")
    return len(records), digest.hexdigest()


def gff_stream(path):
    digest, count = hashlib.sha256(), 0
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if line.strip() and not line.startswith("#"):
                count += 1
                digest.update(line.rstrip("\\r\\n").encode("utf-8") + b"\\n")
    return count, digest.hexdigest()


def gff_materialized(path):
    with path.open(encoding="utf-8") as handle:
        lines = handle.readlines()
    records = [line for line in lines if line.strip() and not line.startswith("#")]
    digest = hashlib.sha256()
    for line in records:
        digest.update(line.rstrip("\\r\\n").encode("utf-8") + b"\\n")
    return len(records), digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, help="FASTA fixture to profile")
    parser.add_argument("--gff", type=Path, help="GFF3 fixture to profile")
    parser.add_argument("--output", type=Path, help="Optional JSON output path")
    args = parser.parse_args()
    if not args.fasta and not args.gff:
        parser.error("provide at least one of --fasta or --gff")

    results = []
    if args.fasta:
        results.extend([
            measure("fasta_stream", args.fasta, fasta_stream),
            measure("fasta_full_dictionary", args.fasta, fasta_dictionary),
        ])
    if args.gff:
        results.extend([
            measure("gff_stream", args.gff, gff_stream),
            measure("gff_readlines", args.gff, gff_materialized),
        ])

    for offset in range(0, len(results), 2):
        pair = results[offset:offset + 2]
        if len(pair) == 2 and (
            pair[0]["records"] != pair[1]["records"]
            or pair[0]["content_digest"] != pair[1]["content_digest"]
        ):
            raise RuntimeError(f"Reader outputs differ for {pair[0]['file']}")

    report = {
        "schema_version": 1,
        "platform": platform.platform(),
        "python": platform.python_version(),
        "results": results,
    }
    rendered = json.dumps(report, indent=2, sort_keys=True) + "\\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(rendered, encoding="utf-8")
    print(rendered, end="")


if __name__ == "__main__":
    main()
