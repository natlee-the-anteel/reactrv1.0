#!/usr/bin/env python3
"""Verify the frozen OrthoDB v11 raw responses and create a portable archive.

The provenance file stores all nine paginated /search responses plus the exact
/orthologs and /fasta requests for each inspected group. Responses may be
recovered from the retained original freeze artifact (offline) or re-fetched
from the version-pinned API. Both paths require exact byte-count and SHA-256
matches against the original manifest.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import socket
import tarfile
import time
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

USER_AGENT = "REACTR-study/1.0 (reproducible research)"
COMPACT_FILES = (
    "study/data/processed/orthodb_groups.tsv",
    "study/data/processed/orthodb_gene_map.tsv",
    "study/data/processed/orthodb_reference.tsv",
    "study/data/processed/query_families.fasta",
    "study/data/processed/orthodb_provenance.json",
    "benchmarks/reference/manifest.json",
)


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def retry_delay(error: HTTPError, attempt: int) -> float:
    value = error.headers.get("Retry-After") if error.headers else None
    if value:
        try:
            return max(0.0, float(value))
        except ValueError:
            try:
                target = parsedate_to_datetime(value)
                return max(0.0, (target - datetime.now(timezone.utc)).total_seconds())
            except (TypeError, ValueError, OverflowError):
                pass
    return min(60.0, float(2 ** attempt))


def fetch_bytes(url: str, timeout: int = 90, attempts: int = 6,
                sleep_fn=time.sleep) -> bytes:
    request = Request(
        url,
        headers={"User-Agent": USER_AGENT, "Accept": "application/json,text/plain,*/*"},
    )
    for attempt in range(attempts):
        try:
            with urlopen(request, timeout=timeout) as response:
                return response.read()
        except HTTPError as exc:
            if exc.code not in {408, 425, 429, 500, 502, 503, 504} or attempt + 1 >= attempts:
                raise RuntimeError(
                    f"OrthoDB request failed after {attempt + 1} attempt(s): "
                    f"{url}: HTTP {exc.code} {exc.reason}"
                ) from exc
            sleep_fn(retry_delay(exc, attempt))
        except (URLError, TimeoutError, socket.timeout) as exc:
            if attempt + 1 >= attempts:
                raise RuntimeError(
                    f"OrthoDB request failed after {attempts} attempts: {url}: {exc}"
                ) from exc
            sleep_fn(min(60.0, float(2 ** attempt)))
    raise RuntimeError(f"No OrthoDB response received for {url}")


def request_records(provenance: dict[str, Any]) -> list[dict[str, Any]]:
    pages = (provenance.get("pagination") or {}).get("pages") or []
    requests = provenance.get("requests") or []
    records = [*pages, *requests]
    expected = {row["path"]: row for row in provenance.get("raw_files") or []}
    observed_paths = [row.get("path") for row in records]
    if len(observed_paths) != len(set(observed_paths)):
        raise ValueError("Provenance contains duplicate raw-response paths")
    if set(observed_paths) != set(expected):
        missing = sorted(set(expected) - set(observed_paths))
        extra = sorted(set(observed_paths) - set(expected))
        raise ValueError(
            "Raw-response inventory does not reconcile with pagination/requests: "
            f"missing={missing[:5]} extra={extra[:5]}"
        )
    for row in records:
        reference = expected[row["path"]]
        if row.get("sha256") != reference.get("sha256") or int(row.get("bytes", -1)) != int(reference.get("bytes", -2)):
            raise ValueError(f"Request metadata and raw_files index disagree for {row['path']}")
        url = row.get("url")
        if not isinstance(url, str) or not url.startswith("https://data.orthodb.org/v11/"):
            raise ValueError(f"Unexpected/non-versioned OrthoDB URL for {row['path']}: {url!r}")
    return records


def read_cached_raw_responses(tar_gz_path: Path, records: list[dict[str, Any]]) -> dict[str, bytes]:
    """Read manifest-listed payloads from the original raw-freeze archive.

    This offline path avoids requiring the live OrthoDB API to be reachable
    during the permanent archival step. Every payload is still checked against
    the original manifest byte count and SHA-256 by replay().
    """
    repo_prefix = Path("study/data/raw")
    expected: dict[str, str] = {}
    for record in records:
        relative = Path(record["path"])
        try:
            relative = relative.relative_to(repo_prefix)
        except ValueError as exc:
            raise ValueError(f"Unexpected raw-response path: {record['path']}") from exc
        member_name = relative.as_posix()
        if member_name in expected:
            raise ValueError(f"Duplicate archive member requested: {member_name}")
        expected[member_name] = record["path"]

    payloads: dict[str, bytes] = {}
    with tarfile.open(tar_gz_path, mode="r:gz") as archive:
        members = {member.name: member for member in archive.getmembers() if member.isfile()}
        for member_name, repository_path in expected.items():
            candidates = [member_name, f"orthodb_v11/{member_name}"]
            member = next((members[name] for name in candidates if name in members), None)
            if member is None:
                raise FileNotFoundError(
                    f"Frozen raw response {repository_path} is absent from {tar_gz_path}"
                )
            handle = archive.extractfile(member)
            if handle is None:
                raise OSError(f"Could not read archive member {member.name}")
            payloads[repository_path] = handle.read()
    return payloads

def replay(repo_root: Path, output_dir: Path, sleep_fn=time.sleep, source_archive_tar_gz: Path | None = None, source_workflow_run_id: int | None = None, source_artifact_id: int | None = None, source_artifact_name: str | None = None) -> dict[str, Any]:
    repo_root = repo_root.resolve()
    output_dir = output_dir.resolve()
    provenance_path = repo_root / "study/data/processed/orthodb_provenance.json"
    if not provenance_path.is_file():
        raise FileNotFoundError(provenance_path)
    provenance_bytes = provenance_path.read_bytes()
    provenance = json.loads(provenance_bytes)
    if provenance.get("release") not in {"v11", "v11.0", "OrthoDB v11.0"}:
        raise ValueError(f"Unexpected OrthoDB release in provenance: {provenance.get('release')!r}")
    if provenance.get("api_base") != "https://data.orthodb.org/v11":
        raise ValueError("OrthoDB API base is not the pinned v11 endpoint")

    records = request_records(provenance)
    cached_payloads = (
        read_cached_raw_responses(source_archive_tar_gz, records)
        if source_archive_tar_gz is not None else None
    )
    verified: list[dict[str, Any]] = []
    last_fasta_request = 0.0

    for index, record in enumerate(records, 1):
        endpoint = str(record.get("endpoint", ""))
        if endpoint == "fasta":
            wait = 1.1 - (time.monotonic() - last_fasta_request)
            if last_fasta_request and wait > 0:
                sleep_fn(wait)
        print(
            f"[OrthoDB raw archive] {index}/{len(records)} {endpoint} "
            f"{record['url']}",
            flush=True,
        )
        if cached_payloads is None:
            payload = fetch_bytes(record["url"], sleep_fn=sleep_fn)
        else:
            payload = cached_payloads[record["path"]]
        observed_bytes = len(payload)
        observed_sha = sha256_bytes(payload)
        expected_bytes = int(record["bytes"])
        expected_sha = str(record["sha256"])
        if observed_bytes != expected_bytes or observed_sha != expected_sha:
            raise ValueError(
                f"Raw response drift for {record['path']}: "
                f"bytes {observed_bytes} != {expected_bytes} or "
                f"SHA-256 {observed_sha} != {expected_sha}"
            )

        destination = output_dir / record["path"]
        destination.parent.mkdir(parents=True, exist_ok=True)
        temporary = destination.with_name(destination.name + ".tmp")
        temporary.write_bytes(payload)
        os.replace(temporary, destination)

        verified.append({
            "path": record["path"],
            "url": record["url"],
            "endpoint": endpoint,
            "parameters": record.get("parameters", {}),
            "bytes": observed_bytes,
            "sha256": observed_sha,
            "matches_frozen_provenance": True,
        })
        if endpoint == "fasta":
            last_fasta_request = time.monotonic()

    copied_compact: list[dict[str, Any]] = []
    for relative in COMPACT_FILES:
        source = repo_root / relative
        if not source.is_file() or source.stat().st_size == 0:
            raise FileNotFoundError(f"Missing compact frozen OrthoDB file: {relative}")
        if relative.endswith("orthodb_provenance.json") and source.read_bytes() != provenance_bytes:
            raise ValueError("OrthoDB provenance file changed during raw replay")
        destination = output_dir / relative
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_bytes(source.read_bytes())
        copied_compact.append({
            "path": relative,
            "bytes": destination.stat().st_size,
            "sha256": sha256_file(destination),
        })

    original_archive = None
    if source_archive_tar_gz is not None:
        original_archive = {
            "file_name": source_archive_tar_gz.name,
            "bytes": source_archive_tar_gz.stat().st_size,
            "sha256": sha256_file(source_archive_tar_gz),
            "workflow_run_id": source_workflow_run_id,
            "artifact_id": source_artifact_id,
            "artifact_name": source_artifact_name,
        }

    summary = {
        "schema_version": "1.0.0",
        "created_at_utc": datetime.now(timezone.utc).isoformat(),
        "resource": "OrthoDB",
        "release": provenance["release"],
        "api_base": provenance["api_base"],
        "source_provenance_path": str(provenance_path.relative_to(repo_root)),
        "source_provenance_sha256": sha256_bytes(provenance_bytes),
        "verification_source": (
            f"original raw-freeze artifact: {source_archive_tar_gz.name}"
            if source_archive_tar_gz is not None else "live version-pinned OrthoDB v11 API"
        ),
        "original_raw_freeze_artifact": original_archive,
        "raw_request_count": len(verified),
        "raw_bytes_total": sum(row["bytes"] for row in verified),
        "raw_files": verified,
        "compact_frozen_files": copied_compact,
        "selection": provenance["selection"],
        "interpretation": (
            "Every response in this verification bundle exactly matched the byte count "
            "and SHA-256 recorded when the OrthoDB v11 pilot was originally frozen. "
            "When the offline path is used, the original retained workflow artifact is "
            "the transport source; individual payload hashes still trace to the freeze manifest. "
            "This release preserves raw API evidence for the selected pilot; it is not an exhaustive "
            "download of all orthologous groups."
        ),
    }
    report = output_dir / "ORTHODB-RAW-ARCHIVE-VERIFICATION.json"
    report.write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(json.dumps({
        "raw_request_count": summary["raw_request_count"],
        "raw_bytes_total": summary["raw_bytes_total"],
        "provenance_sha256": summary["source_provenance_sha256"],
        "status": "verified",
    }, indent=2))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path("."))
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument(
        "--source-archive-tar-gz", type=Path,
        help="Verify against the original raw-freeze tar.gz instead of re-fetching the live API.",
    )
    parser.add_argument("--source-workflow-run-id", type=int)
    parser.add_argument("--source-artifact-id", type=int)
    parser.add_argument("--source-artifact-name")
    args = parser.parse_args()
    replay(
        args.repo_root,
        args.output_dir,
        source_archive_tar_gz=args.source_archive_tar_gz,
        source_workflow_run_id=args.source_workflow_run_id,
        source_artifact_id=args.source_artifact_id,
        source_artifact_name=args.source_artifact_name,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
