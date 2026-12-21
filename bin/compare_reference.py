#!/usr/bin/env python3
"""Compare predicted gene-family assignments with a pinned reference TSV.

Input tables are tab-separated with columns gene_id and family_id. The
reference file is never modified. Identifier aliases are explicit and
one-to-many gene/family relationships are represented as sets of pairs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable

SCHEMA_VERSION = "1.0.0"
REQUIRED_COLUMNS = {"gene_id", "family_id"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_tsv(path: Path, required: set[str]) -> list[dict[str, str]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not required.issubset(reader.fieldnames):
            raise ValueError(f"{path}: required columns are {sorted(required)}")
        rows = []
        for line, row in enumerate(reader, 2):
            gene = (row.get("gene_id") or "").strip()
            family = (row.get("family_id") or "").strip()
            if not gene or not family:
                raise ValueError(f"{path}:{line}: gene_id and family_id must be non-empty")
            rows.append({"gene_id": gene, "family_id": family})
    return rows


def read_aliases(path: Path | None) -> dict[str, str]:
    if path is None:
        return {}
    mapping: dict[str, str] = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or not {"alias", "canonical_id"}.issubset(reader.fieldnames):
            raise ValueError("alias TSV requires alias and canonical_id columns")
        for line, row in enumerate(reader, 2):
            alias, canonical = (row.get("alias") or "").strip(), (row.get("canonical_id") or "").strip()
            if not alias or not canonical:
                raise ValueError(f"{path}:{line}: alias and canonical_id must be non-empty")
            if alias in mapping and mapping[alias] != canonical:
                raise ValueError(f"{path}:{line}: alias {alias!r} maps to multiple canonical IDs")
            mapping[alias] = canonical
    return mapping


def canonical_id(value: str, aliases: dict[str, str], isoform_pattern: str | None) -> str:
    # Exact alias mapping takes precedence. Isoform collapsing is opt-in and
    # only applied when the user supplies a documented regular expression.
    if value in aliases:
        return aliases[value]
    if isoform_pattern:
        return re.sub(isoform_pattern, "", value)
    return value


def assignment_pairs(rows: Iterable[dict[str, str]], aliases: dict[str, str],
                     isoform_pattern: str | None) -> tuple[set[tuple[str, str]], set[str]]:
    pairs: set[tuple[str, str]] = set()
    families_by_gene: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        gene = canonical_id(row["gene_id"], aliases, isoform_pattern)
        family = row["family_id"].strip()
        pairs.add((gene, family))
        families_by_gene[gene].add(family)
    ambiguous = {gene for gene, families in families_by_gene.items() if len(families) > 1}
    return pairs, ambiguous


def compare(predictions: list[dict[str, str]], reference: list[dict[str, str]],
            aliases: dict[str, str] | None = None,
            isoform_pattern: str | None = None) -> dict:
    aliases = aliases or {}
    pred_pairs, pred_ambiguous = assignment_pairs(predictions, aliases, isoform_pattern)
    ref_pairs, ref_ambiguous = assignment_pairs(reference, aliases, isoform_pattern)
    ambiguous_genes = pred_ambiguous | ref_ambiguous
    # Exclude every pair for a gene whose reference or predicted family
    # assignment is internally ambiguous; report exclusions explicitly.
    pred_eval = {p for p in pred_pairs if p[0] not in ambiguous_genes}
    ref_eval = {p for p in ref_pairs if p[0] not in ambiguous_genes}
    tp = pred_eval & ref_eval
    fp = pred_eval - ref_eval
    fn = ref_eval - pred_eval
    precision = len(tp) / len(pred_eval) if pred_eval else None
    recall = len(tp) / len(ref_eval) if ref_eval else None
    f1 = (2 * precision * recall / (precision + recall)
          if precision is not None and recall is not None and precision + recall else
          (0.0 if precision == 0 or recall == 0 else None))
    return {
        "schema_version": SCHEMA_VERSION,
        "metric": "gene_family_assignment_pair_micro",
        "interpretation": "Agreement with the supplied reference only; not absolute biological truth.",
        "counts": {
            "predicted_pairs_total": len(pred_pairs), "reference_pairs_total": len(ref_pairs),
            "ambiguous_gene_ids_excluded": len(ambiguous_genes),
            "predicted_pairs_evaluated": len(pred_eval), "reference_pairs_evaluated": len(ref_eval),
            "true_positive_pairs": len(tp), "false_positive_pairs": len(fp),
            "false_negative_pairs": len(fn), "unmatched_predicted_pairs": len(fp),
            "reference_pairs_not_recovered": len(fn),
        },
        "metrics": {"precision": precision, "recall": recall, "f1": f1,
                    "reference_coverage": recall},
        "ambiguous_gene_ids": sorted(ambiguous_genes),
        "false_positive_pairs": [list(p) for p in sorted(fp)],
        "false_negative_pairs": [list(p) for p in sorted(fn)],
        "matching_rules": {
            "gene_ids": "Exact match after explicit alias-table lookup; no implicit version stripping.",
            "isoforms": "Preserved by default; optional user-supplied regex collapses IDs before matching.",
            "families": "Exact family_id match; multiple family assignments are retained as pairs.",
            "ambiguity": "Genes assigned to multiple families on either side are excluded from pair metrics and listed.",
            "unit": "Unique (canonical_gene_id, family_id) pairs; micro-averaged.",
        },
        "limitations": [
            "Reference annotations may be incomplete, outdated, or taxonomically mismatched.",
            "Precision/recall quantify assignment agreement, not biological correctness.",
            "Ambiguous genes are excluded rather than forced into a single family.",
        ],
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True, help="TSV with gene_id and family_id")
    parser.add_argument("--reference", type=Path, required=True, help="Pinned reference TSV with gene_id and family_id")
    parser.add_argument("--reference-sha256", required=True, help="Expected SHA-256 of the reference TSV")
    parser.add_argument("--aliases", type=Path, help="Optional TSV with alias and canonical_id columns")
    parser.add_argument("--isoform-regex", help="Optional regex replaced with empty string; preserve isoforms by default")
    parser.add_argument("--output", type=Path, required=True, help="JSON report path")
    args = parser.parse_args(argv)
    try:
        actual = sha256(args.reference)
        if actual.lower() != args.reference_sha256.lower():
            raise ValueError(f"reference checksum mismatch: expected {args.reference_sha256}, got {actual}")
        predictions = read_tsv(args.predictions, REQUIRED_COLUMNS)
        reference = read_tsv(args.reference, REQUIRED_COLUMNS)
        aliases = read_aliases(args.aliases)
        report = compare(predictions, reference, aliases, args.isoform_regex)
        report["inputs"] = {
            "predictions": str(args.predictions), "reference": str(args.reference),
            "reference_sha256": actual, "aliases": str(args.aliases) if args.aliases else None,
            "isoform_regex": args.isoform_regex,
        }
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(json.dumps(report, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        print(json.dumps({"output": str(args.output), "metrics": report["metrics"],
                          "counts": report["counts"]}, sort_keys=True))
        return 0
    except (OSError, ValueError, re.error) as exc:
        print(f"reference comparison failed: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
