#!/usr/bin/env python3
"""Apply REACTR's minimal bounds-safety patch to pinned MCScanX v1.0.0."""

from __future__ import annotations

import argparse
from pathlib import Path

PATCH_ID = "dag-score-vector-bounds-v1"

OLD_DECLARATION = """    int i, n=score.size();

    // should be sorted by y incremental
    Max_Y = score[n-1].y;"""

NEW_DECLARATION = """    if (score.empty()) return;
    int i;

    // should be sorted by y incremental
    Max_Y = score.back().y;"""

OLD_REVERSE_LOOP = """    for (i=0; i<n; i++)
        score[i].y = Max_Y - score[i].y + 1;"""

NEW_REVERSE_LOOP = """    // print_chains() can compact score; use its current size.
    for (i=0; i<static_cast<int>(score.size()); i++)
        score[i].y = Max_Y - score[i].y + 1;"""


def patch_dagchainer_text(source: str) -> str:
    """Patch exactly the pinned upstream code; fail closed on source drift."""
    declaration_patched = NEW_DECLARATION in source
    loop_patched = NEW_REVERSE_LOOP in source
    if declaration_patched and loop_patched:
        return source
    if declaration_patched != loop_patched:
        raise ValueError("MCScanX dagchainer.cc is only partially patched")
    if source.count(OLD_DECLARATION) != 1:
        raise ValueError("Pinned MCScanX dagchainer.cc does not contain the expected score initialization")
    if source.count(OLD_REVERSE_LOOP) != 1:
        raise ValueError("Pinned MCScanX dagchainer.cc does not contain the expected reverse-coordinate loop")
    return source.replace(OLD_DECLARATION, NEW_DECLARATION, 1).replace(
        OLD_REVERSE_LOOP, NEW_REVERSE_LOOP, 1
    )


def patch_file(path: Path) -> bool:
    original = path.read_text(encoding="utf-8")
    patched = patch_dagchainer_text(original)
    if patched == original:
        return False
    path.write_text(patched, encoding="utf-8")
    return True


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="Pinned MCScanX dagchainer.cc path")
    args = parser.parse_args()
    changed = patch_file(args.source)
    print(f"MCScanX patch {PATCH_ID}: {'applied' if changed else 'already present'} ({args.source})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
