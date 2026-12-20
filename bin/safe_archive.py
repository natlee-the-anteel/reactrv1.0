"""Validate and safely extract downloaded ZIP archives."""

from __future__ import annotations

import stat
import zipfile
from pathlib import Path, PurePosixPath


def validate_zip_archive(archive_path: str | Path) -> None:
    """Reject corrupt archives, traversal paths, and symbolic-link entries."""
    try:
        with zipfile.ZipFile(archive_path) as archive:
            bad_member = archive.testzip()
            if bad_member is not None:
                raise ValueError(f"Corrupt ZIP member: {bad_member}")
            for info in archive.infolist():
                name = info.filename
                member = PurePosixPath(name)
                if (
                    not name
                    or "\\" in name
                    or member.is_absolute()
                    or any(part in ("..", "") for part in member.parts)
                ):
                    raise ValueError(f"Unsafe ZIP member path: {name!r}")
                if member.parts and ":" in member.parts[0]:
                    raise ValueError(f"Unsafe ZIP member path: {name!r}")
                mode = info.external_attr >> 16
                if stat.S_ISLNK(mode):
                    raise ValueError(f"ZIP symbolic links are not allowed: {name!r}")
    except zipfile.BadZipFile as exc:
        raise ValueError(f"Invalid ZIP archive: {archive_path}") from exc


def safe_extract_zip(archive_path: str | Path, destination: str | Path) -> None:
    """Validate every member before extracting any archive contents."""
    validate_zip_archive(archive_path)
    root = Path(destination).resolve()
    root.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(archive_path) as archive:
        for info in archive.infolist():
            target = (root / Path(*PurePosixPath(info.filename).parts)).resolve()
            try:
                target.relative_to(root)
            except ValueError as exc:
                raise ValueError(
                    f"ZIP member escapes extraction directory: {info.filename!r}"
                ) from exc
        archive.extractall(root)
