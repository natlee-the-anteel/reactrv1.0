#!/usr/bin/env python3
"""Build explicit prediction-to-NCBI CDS crosswalks from exact identifiers.

No gene symbols, descriptions, substrings, version stripping, or sequence-similarity
matching are used to create aliases. Relationships are resolved only through
NCBI FASTA identifiers/tags and the GFF3 ID/Parent/protein_id/transcript_id graph.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.parse import unquote

from Bio import SeqIO

ALIAS_COLUMNS = (
    "prediction_id",
    "reference_cds_id",
    "reference_protein_id",
    "reference_rna_id",
    "reference_gene_id",
    "reference_gff_transcript_id",
)
GFF_TRANSCRIPT_TYPES = {"mrna", "transcript", "ncrna", "rrna", "trna", "lnc_rna"}
GFF_GENE_TYPES = {"gene", "pseudogene"}
HEADER_TAG = re.compile(r"\[([^=\]]+)=([^\]]*)\]")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def header_tags(description: str) -> dict[str, str]:
    """Read NCBI bracketed FASTA defline tags without guessing identifiers."""
    result: dict[str, str] = {}
    for key, value in HEADER_TAG.findall(description):
        result[key.strip().lower()] = value.strip()
    return result


def read_fasta(path: Path) -> tuple[dict[str, Any], set[str], int]:
    """Read FASTA while retaining duplicate identifiers as explicit exceptions."""
    records: dict[str, Any] = {}
    duplicates: set[str] = set()
    count = 0
    for record in SeqIO.parse(str(path), "fasta"):
        count += 1
        if record.id in records:
            duplicates.add(record.id)
        else:
            records[record.id] = record
    for identifier in duplicates:
        records.pop(identifier, None)
    if count == 0:
        raise ValueError(f"{path}: FASTA contains no records")
    return records, duplicates, count


def parse_gff_attributes(raw: str) -> dict[str, list[str]]:
    attributes: dict[str, list[str]] = {}
    for item in raw.strip().split(";"):
        if not item or "=" not in item:
            continue
        key, value = item.split("=", 1)
        attributes[unquote(key)] = [unquote(part) for part in value.split(",")]
    return attributes


def load_gff3(path: Path) -> tuple[dict[str, dict[str, Any]], dict[str, list[str]],
                                   dict[str, list[dict[str, Any]]], dict[str, list[str]]]:
    """Index only gene, transcript and CDS relationships needed by the crosswalk.

    Large NCBI GFF3 files contain millions of exon/region/sequence rows. Retaining
    every row as a Python dict needlessly multiplies memory use. We still scan the
    complete file and validate its 9-column structure, but retain only gene and
    transcript feature metadata, transcript Parent edges, and CDS rows grouped
    by exact protein_id.
    """
    features: dict[str, dict[str, Any]] = {}
    parents: dict[str, list[str]] = defaultdict(list)
    cds_by_protein: dict[str, list[dict[str, Any]]] = defaultdict(list)
    transcript_features: dict[str, list[str]] = defaultdict(list)

    retained_rows = 0
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if line_number % 500000 == 0:
                print(
                    f"[GFF3 crosswalk] scanned {line_number:,} rows; "
                    f"retained {retained_rows:,} gene/transcript/CDS rows",
                    flush=True,
                )
            if not line.strip() or line.startswith("#"):
                continue
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) != 9:
                raise ValueError(f"{path}:{line_number}: expected 9 GFF3 columns")

            seqid, _source, kind, start, end, _score, strand, phase, raw_attrs = columns
            kind_lower = kind.lower()
            if kind_lower not in GFF_GENE_TYPES | GFF_TRANSCRIPT_TYPES | {"cds"}:
                continue
            retained_rows += 1

            try:
                start_i, end_i = int(start), int(end)
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: invalid feature coordinates") from exc

            attrs = parse_gff_attributes(raw_attrs)
            if start_i < 1 or end_i < 1:
                raise ValueError(f"{path}:{line_number}: invalid 1-based inclusive interval")
            noncanonical_trans_splicing = end_i < start_i
            if noncanonical_trans_splicing:
                # NCBI represents some RNA-edited/trans-spliced organellar
                # transcripts with a descending interval and unknown strand.
                # Their exact ID/Parent graph is still useful for crosswalks,
                # but the interval must be retained as an explicit exception
                # rather than normalized or used as an ordinary genomic span.
                exception_text = " ".join(attrs.get("exception", [])).lower()
                if (
                    kind_lower not in GFF_TRANSCRIPT_TYPES
                    or "trans-splicing" not in exception_text
                ):
                    raise ValueError(f"{path}:{line_number}: invalid 1-based inclusive interval")

            identifiers = attrs.get("ID", [])
            feature = {
                "type": kind,
                "seqid": seqid,
                "start": start_i,
                "end": end_i,
                "strand": strand,
                "phase": phase,
                "attributes": attrs,
                "line_number": line_number,
            }
            if noncanonical_trans_splicing:
                feature["coordinate_status"] = "noncanonical_trans_splicing_interval"

            if kind_lower in GFF_GENE_TYPES or kind_lower in GFF_TRANSCRIPT_TYPES:
                for identifier in identifiers:
                    existing = features.get(identifier)
                    if existing and existing["type"].lower() != kind_lower:
                        raise ValueError(
                            f"{path}:{line_number}: GFF3 ID {identifier!r} is reused "
                            "for different retained feature types"
                        )
                    if not existing:
                        # Gene rows need only their type; transcript rows retain
                        # attributes because transcript_id is used in exact joins.
                        features[identifier] = (
                            {"type": kind} if kind_lower in GFF_GENE_TYPES else feature
                        )

                if kind_lower in GFF_TRANSCRIPT_TYPES:
                    for parent in attrs.get("Parent", []):
                        if parent:
                            for identifier in identifiers:
                                parents[identifier].append(parent)
                    for transcript_id in attrs.get("transcript_id", []):
                        if transcript_id:
                            for identifier in identifiers:
                                transcript_features[transcript_id].append(identifier)

            if kind_lower == "cds":
                protein_ids = attrs.get("protein_id", [])
                if not protein_ids:
                    # CDS rows without a protein_id are retained only through
                    # their exact Parent transcript in a later fallback path.
                    protein_ids = []
                for protein_id in protein_ids:
                    if protein_id:
                        cds_by_protein[protein_id].append(feature)

    for feature_id, values in list(parents.items()):
        parents[feature_id] = list(dict.fromkeys(values))
    for transcript_id, values in list(transcript_features.items()):
        transcript_features[transcript_id] = list(dict.fromkeys(values))
    return features, parents, cds_by_protein, transcript_features


def index_fasta_accessions(records: dict[str, Any], tag_name: str) -> dict[str, list[str]]:
    index: dict[str, list[str]] = defaultdict(list)
    for record_id, record in records.items():
        tagged = header_tags(record.description).get(tag_name)
        for accession in dict.fromkeys(value for value in (record_id, tagged) if value):
            index[accession].append(record_id)
    return index


def unique_value(values: list[str]) -> str | None:
    distinct = list(dict.fromkeys(value for value in values if value))
    return distinct[0] if len(distinct) == 1 else None


def gff_relationships(
    protein_id: str,
    cds_features: dict[str, list[dict[str, Any]]],
    features: dict[str, dict[str, Any]],
    parents: dict[str, list[str]],
    transcript_features: dict[str, list[str]],
    rna_index: dict[str, list[str]],
) -> dict[str, Any]:
    """Resolve a protein's transcript, RNA FASTA record, and gene by exact links."""
    rows = cds_features.get(protein_id, [])
    transcript_ids: list[str] = []
    transcript_gff_ids: list[str] = []

    for row in rows:
        attrs = row["attributes"]
        transcript_ids.extend(attrs.get("transcript_id", []))
        # NCBI CDS rows normally carry the Parent transcript directly.
        # Do not build a global ID index for all CDS/exon/region rows.
        transcript_gff_ids.extend(attrs.get("Parent", []))

    for transcript_id in transcript_ids:
        transcript_gff_ids.extend(transcript_features.get(transcript_id, []))

    transcript_gff_ids = [
        identifier for identifier in dict.fromkeys(transcript_gff_ids)
        if identifier in features
        and features[identifier]["type"].lower() in GFF_TRANSCRIPT_TYPES
    ]
    transcript_gff_id = unique_value(transcript_gff_ids)

    explicit_transcript_accessions: list[str] = []
    if transcript_gff_id:
        explicit_transcript_accessions.extend(
            features[transcript_gff_id]["attributes"].get("transcript_id", [])
        )
    explicit_transcript_accessions.extend(transcript_ids)
    transcript_accession = unique_value(explicit_transcript_accessions)

    rna_record_id = None
    rna_candidates: list[str] = []
    if transcript_accession:
        rna_candidates.extend(rna_index.get(transcript_accession, []))
    if transcript_gff_id:
        # Direct equality of the complete feature and FASTA identifiers is an
        # exact cross-file match, not a prefix or version-normalization heuristic.
        rna_candidates.extend(rna_index.get(transcript_gff_id, []))
    rna_record_id = unique_value(rna_candidates)

    gene_ids: list[str] = []
    if transcript_gff_id:
        for parent in parents.get(transcript_gff_id, []):
            if parent in features and features[parent]["type"].lower() in GFF_GENE_TYPES:
                gene_ids.append(parent)
    gene_id = unique_value(gene_ids)

    return {
        "transcript_gff_id": transcript_gff_id,
        "transcript_accession": transcript_accession,
        "rna_record_id": rna_record_id,
        "gene_id": gene_id,
        "transcript_gff_candidates": sorted(set(transcript_gff_ids)),
        "gene_candidates": sorted(set(gene_ids)),
    }


def write_tsv(path: Path, rows: list[dict[str, Any]], columns: tuple[str, ...] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if columns is None:
        columns = tuple(dict.fromkeys(key for row in rows for key in row))
    if not columns:
        columns = ("status",)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(columns), delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def build_crosswalk(
    species: str,
    predicted_cds_path: Path,
    reference_cds_path: Path,
    reference_proteins_path: Path,
    reference_rna_path: Path,
    reference_gff3_path: Path,
    output_dir: Path,
) -> dict[str, Any]:
    print(f"[{species}] reading prediction and NCBI FASTA records", flush=True)
    predictions, prediction_duplicates, prediction_total = read_fasta(predicted_cds_path)
    reference_cds, reference_cds_duplicates, reference_cds_total = read_fasta(reference_cds_path)
    reference_proteins, protein_duplicates, protein_total = read_fasta(reference_proteins_path)
    reference_rna, rna_duplicates, rna_total = read_fasta(reference_rna_path)

    # NCBI Datasets CDS FASTA deflines include a protein_id tag. Do not derive
    # it by splitting the lcl| sequence ID or stripping suffixes.
    reference_cds_by_protein: dict[str, list[str]] = defaultdict(list)
    for record_id, record in reference_cds.items():
        protein_id = header_tags(record.description).get("protein_id")
        if protein_id:
            reference_cds_by_protein[protein_id].append(record_id)

    protein_index = index_fasta_accessions(reference_proteins, "protein_id")
    rna_index = index_fasta_accessions(reference_rna, "transcript_id")
    print(
        f"[{species}] indexing exact IDs and transcript/gene relationships from {reference_gff3_path} "
        f"({reference_gff3_path.stat().st_size:,} bytes)",
        flush=True,
    )
    features, parents, cds_features, transcript_features = load_gff3(reference_gff3_path)
    print(
        f"[{species}] GFF3 index ready: {len(features):,} retained gene/transcript IDs; "
        f"{sum(map(len, cds_features.values())):,} CDS rows grouped by protein",
        flush=True,
    )

    # Match predicted IDs only through exact protein_id, exact GFF CDS ID, or
    # exact transcript_id when the linked transcript resolves to one protein.
    gff_cds_id_to_proteins: dict[str, list[str]] = defaultdict(list)
    gff_transcript_to_proteins: dict[str, list[str]] = defaultdict(list)
    for protein_id, rows in cds_features.items():
        for row in rows:
            for identifier in row["attributes"].get("ID", []):
                gff_cds_id_to_proteins[identifier].append(protein_id)
            for transcript_id in row["attributes"].get("transcript_id", []):
                gff_transcript_to_proteins[transcript_id].append(protein_id)
            for parent_id in row["attributes"].get("Parent", []):
                parent = features.get(parent_id)
                if parent and "attributes" in parent:
                    for transcript_id in parent["attributes"].get("transcript_id", []):
                        gff_transcript_to_proteins[transcript_id].append(protein_id)

    for index in (gff_cds_id_to_proteins, gff_transcript_to_proteins):
        for key, values in list(index.items()):
            index[key] = list(dict.fromkeys(values))

    exceptions: list[dict[str, Any]] = []
    noncanonical_gff_features = [
        (feature_id, feature)
        for feature_id, feature in features.items()
        if feature.get("coordinate_status") == "noncanonical_trans_splicing_interval"
    ]
    for feature_id, feature in noncanonical_gff_features:
        exception_values = feature["attributes"].get("exception", [])
        exceptions.append({
            "category": "noncanonical_gff3_trans_splicing_interval",
            "prediction_id": "",
            "detail": (
                f"Retained exact GFF3 transcript {feature_id!r} from line "
                f"{feature['line_number']} with descending interval "
                f"{feature['start']}..{feature['end']}, strand {feature['strand']!r}, "
                f"and NCBI exception {exception_values!r}. Coordinates were not "
                "normalized; this feature was used only for exact ID/Parent relationships."
            ),
        })
    for record_id in sorted(prediction_duplicates):
        exceptions.append({
            "category": "duplicate_prediction_fasta_id",
            "prediction_id": record_id,
            "detail": "Prediction FASTA identifier occurs more than once.",
        })
    for record_id in sorted(reference_cds_duplicates):
        exceptions.append({
            "category": "duplicate_reference_cds_fasta_id",
            "prediction_id": "",
            "detail": f"Reference CDS FASTA identifier occurs more than once: {record_id}",
        })
    for record_id in sorted(protein_duplicates):
        exceptions.append({
            "category": "duplicate_reference_protein_fasta_id",
            "prediction_id": "",
            "detail": f"Reference protein FASTA identifier occurs more than once: {record_id}",
        })
    for record_id in sorted(rna_duplicates):
        exceptions.append({
            "category": "duplicate_reference_rna_fasta_id",
            "prediction_id": "",
            "detail": f"Reference RNA FASTA identifier occurs more than once: {record_id}",
        })

    candidate_rows: list[dict[str, Any]] = []
    for prediction_id in sorted(predictions):
        candidates: list[str] = []
        if prediction_id in cds_features:
            candidates.append(prediction_id)
        candidates.extend(gff_cds_id_to_proteins.get(prediction_id, []))
        candidates.extend(gff_transcript_to_proteins.get(prediction_id, []))
        candidate_proteins = list(dict.fromkeys(candidates))

        # The most direct identifier is a versioned protein accession. Keep
        # only exact identifiers, and never map via gene symbol or description.
        if not candidate_proteins and prediction_id in reference_cds_by_protein:
            candidate_proteins = [prediction_id]

        if len(candidate_proteins) == 0:
            exceptions.append({
                "category": "prediction_without_exact_ncbi_protein_id",
                "prediction_id": prediction_id,
                "detail": "No exact protein_id, CDS ID, or transcript_id match in the frozen NCBI GFF3.",
            })
            candidate_rows.append({"prediction_id": prediction_id, "candidate_proteins": []})
            continue
        if len(candidate_proteins) > 1:
            exceptions.append({
                "category": "ambiguous_prediction_to_protein_mapping",
                "prediction_id": prediction_id,
                "detail": "Exact GFF3 identifiers resolve to multiple protein accessions: "
                          + ",".join(sorted(candidate_proteins)),
            })
            candidate_rows.append({"prediction_id": prediction_id, "candidate_proteins": candidate_proteins})
            continue

        protein_id = candidate_proteins[0]
        cds_ids = reference_cds_by_protein.get(protein_id, [])
        if len(cds_ids) != 1:
            category = "reference_cds_missing" if not cds_ids else "ambiguous_reference_cds_mapping"
            exceptions.append({
                "category": category,
                "prediction_id": prediction_id,
                "detail": (
                    f"Exact protein_id {protein_id!r} resolves to {len(cds_ids)} reference CDS FASTA records."
                ),
            })
            candidate_rows.append({
                "prediction_id": prediction_id, "protein_id": protein_id,
                "candidate_cds_ids": cds_ids,
            })
            continue

        candidate_rows.append({
            "prediction_id": prediction_id,
            "protein_id": protein_id,
            "reference_cds_id": cds_ids[0],
            "candidate_proteins": [protein_id],
        })

    # Enforce one-to-one prediction -> reference CDS mapping globally.
    reverse: dict[str, list[str]] = defaultdict(list)
    for row in candidate_rows:
        if row.get("reference_cds_id"):
            reverse[row["reference_cds_id"]].append(row["prediction_id"])
    ambiguous_reference_ids = {
        reference_id: prediction_ids for reference_id, prediction_ids in reverse.items()
        if len(prediction_ids) > 1
    }
    for reference_id, prediction_ids in ambiguous_reference_ids.items():
        for prediction_id in prediction_ids:
            exceptions.append({
                "category": "reference_cds_mapped_from_multiple_predictions",
                "prediction_id": prediction_id,
                "detail": f"Reference CDS {reference_id!r} is mapped from {len(prediction_ids)} prediction records.",
            })

    aliases: list[dict[str, str]] = []
    resolved = 0
    for row in candidate_rows:
        prediction_id = row["prediction_id"]
        reference_cds_id = row.get("reference_cds_id", "")
        protein_id = row.get("protein_id", "")
        if not reference_cds_id or reference_cds_id in ambiguous_reference_ids:
            aliases.append({
                "prediction_id": prediction_id,
                "reference_cds_id": "",
                "reference_protein_id": "",
                "reference_rna_id": "",
                "reference_gene_id": "",
                "reference_gff_transcript_id": "",
            })
            continue

        protein_records = protein_index.get(protein_id, [])
        if len(protein_records) != 1:
            exceptions.append({
                "category": "reference_protein_missing" if not protein_records else "ambiguous_reference_protein",
                "prediction_id": prediction_id,
                "detail": f"Exact protein accession {protein_id!r} resolves to {len(protein_records)} protein FASTA records.",
            })

        relationships = gff_relationships(
            protein_id, cds_features, features, parents, transcript_features, rna_index
        )
        if not relationships["transcript_gff_id"]:
            exceptions.append({
                "category": "reference_gff_transcript_unresolved",
                "prediction_id": prediction_id,
                "detail": f"No unique transcript feature found for protein_id {protein_id!r}.",
            })
        if not relationships["rna_record_id"]:
            exceptions.append({
                "category": "reference_rna_fasta_unresolved",
                "prediction_id": prediction_id,
                "detail": (
                    f"No unique exact RNA FASTA record found for transcript accession "
                    f"{relationships['transcript_accession']!r}."
                ),
            })
        if not relationships["gene_id"]:
            exceptions.append({
                "category": "reference_gene_parent_unresolved",
                "prediction_id": prediction_id,
                "detail": (
                    f"No unique gene parent found for GFF3 transcript "
                    f"{relationships['transcript_gff_id']!r}."
                ),
            })

        aliases.append({
            "prediction_id": prediction_id,
            "reference_cds_id": reference_cds_id,
            "reference_protein_id": protein_id,
            "reference_rna_id": relationships["rna_record_id"] or "",
            "reference_gene_id": relationships["gene_id"] or "",
            "reference_gff_transcript_id": relationships["transcript_gff_id"] or "",
        })
        resolved += 1

    out = output_dir
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / f"{species}_aliases.tsv", aliases, ALIAS_COLUMNS)
    write_tsv(out / f"{species}_crosswalk_exceptions.tsv", exceptions)
    exception_counts = Counter(row["category"] for row in exceptions)
    input_paths = (
        predicted_cds_path, reference_cds_path, reference_proteins_path,
        reference_rna_path, reference_gff3_path,
    )
    summary = {
        "schema_version": "1.0.0",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "species": species,
        "interpretation": (
            "Crosswalks use exact versioned identifiers and GFF3 Parent relationships only. "
            "No gene-symbol, description, substring, version-stripping, or fuzzy sequence matching. "
            "Missing and ambiguous relationships remain as exceptions."
        ),
        "prediction_records": prediction_total,
        "prediction_unique_identifiers": len(predictions),
        "duplicate_prediction_identifiers": len(prediction_duplicates),
        "reference_cds_records": reference_cds_total,
        "reference_protein_records": protein_total,
        "reference_rna_records": rna_total,
        "reference_gff3_feature_ids": len(features),
        "noncanonical_gff3_trans_splicing_intervals": len(noncanonical_gff_features),
        "prediction_records_with_unique_cds_crosswalk": resolved,
        "prediction_records_without_unique_cds_crosswalk": prediction_total - resolved,
        "crosswalk_coverage_of_predictions": resolved / prediction_total if prediction_total else None,
        "reference_cds_records_with_protein_id": sum(bool(header_tags(record.description).get("protein_id"))
                                                       for record in reference_cds.values()),
        "ambiguous_reference_cds_ids": len(ambiguous_reference_ids),
        "exception_count": len(exceptions),
        "exception_counts": dict(sorted(exception_counts.items())),
        "inputs": {
            str(path): {"bytes": path.stat().st_size, "sha256": sha256(path)}
            for path in input_paths
        },
        "outputs": {
            f"{species}_aliases.tsv": {
                "bytes": (out / f"{species}_aliases.tsv").stat().st_size,
                "sha256": sha256(out / f"{species}_aliases.tsv"),
            },
            f"{species}_crosswalk_exceptions.tsv": {
                "bytes": (out / f"{species}_crosswalk_exceptions.tsv").stat().st_size,
                "sha256": sha256(out / f"{species}_crosswalk_exceptions.tsv"),
            },
        },
    }
    (out / f"{species}_crosswalk_summary.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, sort_keys=True))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", choices=("arabidopsis", "rice"), required=True)
    parser.add_argument("--predicted-cds", type=Path, required=True)
    parser.add_argument("--reference-cds", type=Path, required=True)
    parser.add_argument("--reference-proteins", type=Path, required=True)
    parser.add_argument("--reference-rna", type=Path, required=True)
    parser.add_argument("--reference-gff3", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, default=Path("study/results/sequence"))
    args = parser.parse_args()
    paths = [
        args.predicted_cds, args.reference_cds, args.reference_proteins,
        args.reference_rna, args.reference_gff3,
    ]
    missing = [str(path) for path in paths if not path.is_file()]
    if missing:
        parser.error("required prediction/reference inputs are missing: " + ", ".join(missing))
    build_crosswalk(args.species, *paths, args.output_dir)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
