#!/usr/bin/env python3
"""Crosswalk published blueberry DELLA proteins to a pinned NCBI proteome/GFF3.

The workbook and FASTA sequences are read in memory. Result files contain IDs,
coordinates, lengths and hashes only; they never contain amino-acid strings.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

from Bio import SeqIO
from openpyxl import load_workbook

PUBLISHED = {
    "VdDELLA1": {"locus": "Vadar_g43345", "table1_aa": 562, "table_s1_aa": 561},
    "VdDELLA2": {"locus": "Vadar_g19556", "table1_aa": 582, "table_s1_aa": 581},
    "VdDELLA3": {"locus": "Vadar_g25664", "table1_aa": 542, "table_s1_aa": 541},
}
NCBI_WORKBOOK_MD5 = "d1d59ab93b7b574dab328d89912562a0"
VALID_AA = set("ABCDEFGHIKLMNPQRSTVWXYZUO")


def digest_file(path: Path, algorithm: str = "sha256") -> str:
    digest = hashlib.new(algorithm)
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def normalize_protein(value: object) -> str:
    sequence = "".join(str(value or "").split()).upper().rstrip("*")
    if not sequence or not set(sequence) <= VALID_AA:
        raise ValueError("Invalid or empty amino-acid sequence")
    return sequence


def read_published_sequences(workbook_path: Path) -> dict[str, str]:
    workbook = load_workbook(workbook_path, read_only=True, data_only=True)
    try:
        if "Table S1" not in workbook.sheetnames:
            raise ValueError("Workbook has no 'Table S1' worksheet")
        found: dict[str, str] = {}
        for row_number, row in enumerate(workbook["Table S1"].iter_rows(values_only=True), 1):
            if not row or row[0] is None:
                continue
            name = str(row[0]).strip()
            if name not in PUBLISHED:
                continue
            if name in found:
                raise ValueError(f"Duplicate {name} record in Table S1")
            try:
                sequence = normalize_protein(row[1] if len(row) > 1 else "")
            except ValueError as exc:
                raise ValueError(f"Invalid Table S1 sequence at row {row_number} ({name})") from exc
            expected = PUBLISHED[name]["table_s1_aa"]
            if len(sequence) != expected:
                raise ValueError(f"{name}: expected {expected} aa in Table S1, found {len(sequence)}")
            found[name] = sequence
        if set(found) != set(PUBLISHED):
            raise ValueError(f"Expected three VdDELLA proteins; found {sorted(found)}")
        return found
    finally:
        workbook.close()


def parse_attributes(raw: str) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    for item in raw.strip().split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes[unquote(key)] = [unquote(part) for part in value.split(",")]
    return attributes


def protein_ids(attributes: dict[str, list[str]]) -> list[str]:
    ids = list(attributes.get("protein_id", []))
    if not ids:
        for value in attributes.get("Dbxref", []):
            namespace, separator, accession = value.partition(":")
            if separator and namespace in {"Genbank", "NCBI_GP"} and accession:
                ids.append(accession)
    return list(dict.fromkeys(identifier for identifier in ids if identifier))


def parse_gff3_loci(gff3_path: Path):
    """Map NCBI protein_id through CDS Parent -> transcript Parent -> gene."""
    genes: dict[str, dict] = {}
    transcripts: dict[str, dict] = {}
    transcript_parents: dict[str, set[str]] = defaultdict(set)
    protein_parents: dict[str, set[str]] = defaultdict(set)
    transcript_types = {
        "mrna", "transcript", "ncrna", "lncrna", "rrna", "trna", "snrna",
        "snorna", "scrna", "mirna", "pseudogenic_transcript",
    }

    with gff3_path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"GFF3 line {line_number}: expected 9 columns")
            seqid, _, feature_type, raw_start, raw_end, _, strand, _, raw_attrs = fields
            feature_type = feature_type.lower()
            attrs = parse_attributes(raw_attrs)
            feature_id = (attrs.get("ID") or [None])[0]
            parents = attrs.get("Parent", [])
            try:
                start, end = int(raw_start), int(raw_end)
            except ValueError as exc:
                raise ValueError(f"GFF3 line {line_number}: invalid coordinates") from exc

            if feature_type == "gene" and feature_id:
                if feature_id in genes:
                    raise ValueError(f"Duplicate GFF3 gene ID {feature_id!r}")
                genes[feature_id] = {
                    "chromosome": seqid,
                    "gene_start": start,
                    "gene_end": end,
                    "strand": strand,
                    "locus_tag": (attrs.get("locus_tag") or [""])[0],
                    "gene_name": (attrs.get("gene") or attrs.get("Name") or [""])[0],
                }
            elif feature_type in transcript_types and feature_id:
                if feature_id in transcripts:
                    raise ValueError(f"Duplicate GFF3 transcript ID {feature_id!r}")
                transcripts[feature_id] = {
                    "orig_ids": attrs.get("orig_transcript_id", [])
                    + attrs.get("transcript_id", [])
                    + attrs.get("Name", [])
                }
                transcript_parents[feature_id].update(parents)
            elif feature_type == "cds":
                for protein_id in protein_ids(attrs):
                    protein_parents[protein_id].update(parents)

    mappings: dict[str, list[dict]] = defaultdict(list)
    for protein_id, parents in protein_parents.items():
        for parent in sorted(parents):
            transcript_id = "" if parent in genes else parent
            gene_ids = {parent} if parent in genes else transcript_parents.get(parent, set())
            if len(gene_ids) != 1:
                mappings[protein_id].append({
                    "transcript_id": transcript_id,
                    "gene_id": ";".join(sorted(gene_ids)),
                    "mapping_status": "ambiguous_or_missing_gene_parent",
                })
                continue
            gene_id = next(iter(gene_ids))
            gene = genes.get(gene_id)
            if gene is None:
                mappings[protein_id].append({
                    "transcript_id": transcript_id,
                    "gene_id": gene_id,
                    "mapping_status": "gene_feature_not_found",
                })
                continue
            transcript = transcripts.get(transcript_id, {})
            mappings[protein_id].append({
                "transcript_id": transcript_id,
                "transcript_orig_ids": ";".join(transcript.get("orig_ids", [])),
                "gene_id": gene_id,
                **gene,
                "mapping_status": "mapped",
            })
    return mappings, len(genes), len(transcripts)


def published_transcript_match(published_id: str, mapping: dict) -> bool:
    transcript_id = mapping.get("transcript_id", "")
    normalized_id = transcript_id.removeprefix("rna-")
    original_ids = mapping.get("transcript_orig_ids", "").split(";")
    return (
        normalized_id == published_id
        or any(value == published_id or value.endswith("|" + published_id) for value in original_ids)
    )


def build_crosswalk(
    workbook: Path,
    proteome: Path,
    gff3: Path,
    output_dir: Path,
    *,
    target_assembly: str,
    target_taxid: int,
    annotation_provider: str,
    annotation_release: str,
    expected_workbook_md5: str,
) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    workbook_md5 = digest_file(workbook, "md5")
    workbook_sha256 = digest_file(workbook)
    if expected_workbook_md5 and workbook_md5.lower() != expected_workbook_md5.lower():
        raise ValueError(
            f"Published workbook MD5 mismatch: expected {expected_workbook_md5}, got {workbook_md5}"
        )

    published = read_published_sequences(workbook)
    published_hashes = {
        name: hashlib.sha256(sequence.encode("ascii")).hexdigest()
        for name, sequence in published.items()
    }

    target_by_hash: dict[str, list[str]] = defaultdict(list)
    target_by_id: dict[str, str] = {}
    for record in SeqIO.parse(proteome, "fasta"):
        sequence = normalize_protein(record.seq)
        if record.id in target_by_id:
            raise ValueError(f"Duplicate target protein FASTA ID {record.id!r}")
        target_by_id[record.id] = sequence
        target_by_hash[hashlib.sha256(sequence.encode("ascii")).hexdigest()].append(record.id)

    gff_mappings, gene_count, transcript_count = parse_gff3_loci(gff3)
    rows: list[dict] = []
    query_results = []

    for name, source in PUBLISHED.items():
        sequence = published[name]
        sequence_hash = published_hashes[name]
        hits = sorted(
            protein_id
            for protein_id in target_by_hash.get(sequence_hash, [])
            if target_by_id[protein_id] == sequence
        )
        sequence_status = (
            "EXACT_UNIQUE" if len(hits) == 1
            else "EXACT_MULTIPLE" if len(hits) > 1
            else "NO_EXACT_MATCH"
        )
        mappings_for_query: list[dict] = []
        if not hits:
            rows.append({
                "published_name": name,
                "published_locus_id": source["locus"],
                "table1_length_aa": source["table1_aa"],
                "table_s1_length_aa": len(sequence),
                "published_sequence_sha256": sequence_hash,
                "exact_protein_match_count": 0,
                "target_protein_id": "",
                "target_protein_length_aa": "",
                "target_transcript_id": "",
                "target_transcript_orig_ids": "",
                "published_transcript_id_match": False,
                "target_gene_id": "",
                "target_locus_tag": "",
                "chromosome": "",
                "gene_start": "",
                "gene_end": "",
                "strand": "",
                "identity_percent": "",
                "query_coverage_percent": "",
                "subject_coverage_percent": "",
                "sequence_match_status": sequence_status,
                "locus_mapping_status": "not_assessed_no_exact_match",
            })
        else:
            for protein_id in hits:
                protein_mappings = gff_mappings.get(protein_id, [])
                mappings_for_query.extend(protein_mappings)
                gene_ids = {
                    mapping.get("gene_id", "")
                    for mapping in protein_mappings
                    if mapping.get("mapping_status") == "mapped" and mapping.get("gene_id")
                }
                mapping_status = (
                    "MAPPED_UNIQUE_GENE"
                    if len(gene_ids) == 1
                    and protein_mappings
                    and all(mapping.get("mapping_status") == "mapped" for mapping in protein_mappings)
                    else "NO_GFF3_PROTEIN_MAPPING" if not protein_mappings
                    else "AMBIGUOUS_OR_INCOMPLETE_GFF3_MAPPING"
                )
                row_mappings = protein_mappings or [{"mapping_status": mapping_status}]
                for mapping in row_mappings:
                    rows.append({
                        "published_name": name,
                        "published_locus_id": source["locus"],
                        "table1_length_aa": source["table1_aa"],
                        "table_s1_length_aa": len(sequence),
                        "published_sequence_sha256": sequence_hash,
                        "exact_protein_match_count": len(hits),
                        "target_protein_id": protein_id,
                        "target_protein_length_aa": len(target_by_id[protein_id]),
                        "target_transcript_id": mapping.get("transcript_id", ""),
                        "target_transcript_orig_ids": mapping.get("transcript_orig_ids", ""),
                        "published_transcript_id_match": (
                            published_transcript_match(source["locus"], mapping)
                            if mapping.get("mapping_status") == "mapped" else False
                        ),
                        "target_gene_id": mapping.get("gene_id", ""),
                        "target_locus_tag": mapping.get("locus_tag", ""),
                        "chromosome": mapping.get("chromosome", ""),
                        "gene_start": mapping.get("gene_start", ""),
                        "gene_end": mapping.get("gene_end", ""),
                        "strand": mapping.get("strand", ""),
                        "identity_percent": 100.0,
                        "query_coverage_percent": 100.0,
                        "subject_coverage_percent": 100.0,
                        "sequence_match_status": sequence_status,
                        "locus_mapping_status": mapping.get("mapping_status", mapping_status),
                    })

        unique_gene_ids = {
            mapping.get("gene_id", "")
            for mapping in mappings_for_query
            if mapping.get("mapping_status") == "mapped" and mapping.get("gene_id")
        }
        transcript_id_match = any(
            published_transcript_match(source["locus"], mapping)
            for mapping in mappings_for_query
        )
        if sequence_status == "EXACT_UNIQUE" and len(unique_gene_ids) == 1 and mappings_for_query and all(
            mapping.get("mapping_status") == "mapped" for mapping in mappings_for_query
        ):
            overall_mapping_status = "MAPPED_UNIQUE_GENE"
        elif sequence_status == "EXACT_UNIQUE" and not mappings_for_query:
            overall_mapping_status = "NO_GFF3_PROTEIN_MAPPING"
        elif sequence_status == "NO_EXACT_MATCH":
            overall_mapping_status = "NOT_ASSESSED_NO_EXACT_MATCH"
        else:
            overall_mapping_status = "AMBIGUOUS_OR_INCOMPLETE_GFF3_MAPPING"

        query_results.append({
            "published_name": name,
            "published_locus_id": source["locus"],
            "table1_length_aa": source["table1_aa"],
            "table_s1_length_aa": len(sequence),
            "published_sequence_sha256": sequence_hash,
            "exact_target_protein_match_count": len(hits),
            "target_protein_ids": hits,
            "sequence_match_status": sequence_status,
            "locus_mapping_status": overall_mapping_status,
            "target_gene_ids": sorted(unique_gene_ids),
            "published_transcript_id_match": transcript_id_match,
        })

    fields = [
        "published_name", "published_locus_id", "table1_length_aa", "table_s1_length_aa",
        "published_sequence_sha256", "exact_protein_match_count", "target_protein_id",
        "target_protein_length_aa", "target_transcript_id", "target_transcript_orig_ids",
        "published_transcript_id_match", "target_gene_id", "target_locus_tag",
        "chromosome", "gene_start", "gene_end", "strand", "identity_percent",
        "query_coverage_percent", "subject_coverage_percent", "sequence_match_status",
        "locus_mapping_status",
    ]
    with (output_dir / "published_della_to_ncbi_target_crosswalk.tsv").open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    status = "PASS" if all(
        item["sequence_match_status"] == "EXACT_UNIQUE"
        and item["locus_mapping_status"] == "MAPPED_UNIQUE_GENE"
        for item in query_results
    ) else "REVIEW"
    summary = {
        "schema_version": "1.0.0",
        "target_assembly": target_assembly,
        "target_taxid": target_taxid,
        "annotation_provider": annotation_provider,
        "annotation_release": annotation_release,
        "method": (
            "Exact amino-acid sequence comparison (SHA-256 index followed by direct "
            "string equality), then NCBI GFF3 protein_id -> transcript Parent -> gene Parent."
        ),
        "workbook_bytes": workbook.stat().st_size,
        "workbook_md5": workbook_md5,
        "workbook_sha256": workbook_sha256,
        "target_protein_records": len(target_by_id),
        "target_gene_features": gene_count,
        "target_transcript_features": transcript_count,
        "target_proteome_sha256": digest_file(proteome),
        "target_annotation_sha256": digest_file(gff3),
        "query_results": query_results,
        "overall_status": status,
        "interpretation": (
            "Exact sequence matches establish sequence identity. Locus status separately "
            "records whether each matching protein resolves to one unambiguous NCBI gene. "
            "No raw sequence strings are written to output files."
        ),
    }
    (output_dir / "published_della_to_ncbi_target_crosswalk_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    report = [
        "# Published DELLA protein-to-locus crosswalk",
        "",
        f"**Status: {status}.**",
        "",
        f"- Target assembly: {target_assembly} (taxid {target_taxid})",
        f"- Target annotation: {annotation_provider}, release {annotation_release}",
        f"- Original workbook MD5: {workbook_md5}",
        f"- Original workbook SHA-256: {workbook_sha256}",
        f"- Target proteome SHA-256: {summary['target_proteome_sha256']}",
        f"- Target annotation SHA-256: {summary['target_annotation_sha256']}",
        "- Matching requires exact amino-acid sequence equality and a unique protein-to-gene mapping.",
        "- Result files contain identifiers, coordinates, lengths and hashes only; no protein sequences.",
        "",
        "| Published protein | Table S1 length (aa) | NCBI protein | NCBI gene | Locus tag | Chromosome | Coordinates | Strand | Status |",
        "|---|---:|---|---|---|---|---|---|---|",
    ]
    for row in rows:
        if row["target_protein_id"]:
            report.append(
                f"| {row['published_name']} | {row['table_s1_length_aa']} "
                f"| {row['target_protein_id']} | {row['target_gene_id']} "
                f"| {row['target_locus_tag']} | {row['chromosome']} "
                f"| {row['gene_start']}–{row['gene_end']} | {row['strand']} "
                f"| {row['sequence_match_status']} / {row['locus_mapping_status']} |"
            )
        else:
            report.append(
                f"| {row['published_name']} | {row['table_s1_length_aa']} "
                "| — | — | — | — | — | — | {row['sequence_match_status']} |"
            )
    (output_dir / "crosswalk_status.md").write_text("\n".join(report) + "\n", encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--proteome", type=Path, required=True)
    parser.add_argument("--gff3", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--target-assembly", default="GCA_020921065.1")
    parser.add_argument("--target-taxid", type=int, default=229202)
    parser.add_argument("--annotation-provider", default="Hulse-KempLab")
    parser.add_argument("--annotation-release", default="2021-11-22")
    parser.add_argument("--expected-workbook-md5", default=NCBI_WORKBOOK_MD5)
    args = parser.parse_args()
    summary = build_crosswalk(
        args.workbook,
        args.proteome,
        args.gff3,
        args.output_dir,
        target_assembly=args.target_assembly,
        target_taxid=args.target_taxid,
        annotation_provider=args.annotation_provider,
        annotation_release=args.annotation_release,
        expected_workbook_md5=args.expected_workbook_md5,
    )
    for item in summary["query_results"]:
        print(
            f"{item['published_name']}: {item['sequence_match_status']} / "
            f"{item['locus_mapping_status']}; target proteins={item['target_protein_ids']}"
        )
    print(f"Overall crosswalk status: {summary['overall_status']}")
    # A REVIEW result remains an auditable output; it does not block the analysis.
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
