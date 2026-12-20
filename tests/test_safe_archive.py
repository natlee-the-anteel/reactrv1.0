import sys
import zipfile
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from safe_archive import safe_extract_zip, validate_zip_archive


def test_safe_archive_extracts_normal_members(tmp_path):
    archive = tmp_path / "valid.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr("ncbi_dataset/data/genome.fna", ">seq\nACGT\n")
    destination = tmp_path / "out"
    safe_extract_zip(archive, destination)
    assert (destination / "ncbi_dataset/data/genome.fna").read_text() == ">seq\nACGT\n"


@pytest.mark.parametrize(
    "member",
    ["../escape.txt", "/absolute.txt", "C:/drive.txt", "folder\\..\\escape.txt"],
)
def test_archive_rejects_unsafe_member_paths(tmp_path, member):
    archive = tmp_path / "unsafe.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr(member, "bad")
    with pytest.raises(ValueError, match="Unsafe ZIP member path"):
        validate_zip_archive(archive)


def test_validation_happens_before_any_extraction(tmp_path):
    archive = tmp_path / "mixed.zip"
    with zipfile.ZipFile(archive, "w") as zf:
        zf.writestr("safe.txt", "safe")
        zf.writestr("../escape.txt", "bad")
    destination = tmp_path / "out"
    with pytest.raises(ValueError):
        safe_extract_zip(archive, destination)
    assert not (destination / "safe.txt").exists()
