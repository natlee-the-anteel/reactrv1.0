import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from patch_mcscanx import (
    NEW_DECLARATION,
    NEW_REVERSE_LOOP,
    OLD_DECLARATION,
    OLD_REVERSE_LOOP,
    patch_dagchainer_text,
)


UPSTREAM_DAG_MAIN = """void dag_main(vector<Score_t> &score, const string &mol_pair)
{
    int i, n=score.size();

    // should be sorted by y incremental
    Max_Y = score[n-1].y;
    // forward direction
    print_chains(score, mol_pair);
    // reverse complement the second coordinate set.
    for (i=0; i<n; i++)
        score[i].y = Max_Y - score[i].y + 1;
    // reverse direction
    print_chains(score, mol_pair);

    score.clear();
}
"""


def test_patches_empty_and_compacted_score_vector_accesses():
    patched = patch_dagchainer_text(UPSTREAM_DAG_MAIN)
    assert NEW_DECLARATION in patched
    assert NEW_REVERSE_LOOP in patched
    assert "score[n-1]" not in patched
    assert "for (i=0; i<n; i++)" not in patched


def test_patch_is_idempotent():
    once = patch_dagchainer_text(UPSTREAM_DAG_MAIN)
    assert patch_dagchainer_text(once) == once


@pytest.mark.parametrize(
    "source",
    [
        UPSTREAM_DAG_MAIN.replace(OLD_DECLARATION, "", 1),
        UPSTREAM_DAG_MAIN.replace(OLD_REVERSE_LOOP, "", 1),
        UPSTREAM_DAG_MAIN.replace("Max_Y = score[n-1].y;", "Max_Y = score[n - 1].y;", 1),
    ],
)
def test_refuses_unrecognized_or_partially_patched_source(source):
    with pytest.raises(ValueError):
        patch_dagchainer_text(source)
