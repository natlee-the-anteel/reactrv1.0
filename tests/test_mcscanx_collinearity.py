from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from mcscanx_collinearity import parse_collinearity_lines


def test_parses_large_alignment_indices_and_120_pairs():
    lines = ["## Alignment 0: score=100 e_value=1e-5 N=60\n"]
    lines.extend(
        f"  {i}-  {i + 1}: geneA{i} geneB{i} 1e-20\n"
        for i in range(60)
    )
    lines.append("## Alignment 100: score=200 e_value=1e-10 N=60\n")
    lines.extend(
        f"  {i}-100: geneC{i} geneD{i} 2e-15\n"
        for i in range(60)
    )

    records = parse_collinearity_lines(lines)

    assert len(records) == 120
    assert len(set(records)) == 120
    assert records[0] == ("geneA0", "geneB0", 0)
    assert records[59] == ("geneA59", "geneB59", 0)
    assert records[60] == ("geneC0", "geneD0", 100)
    assert records[-1] == ("geneC59", "geneD59", 100)


@pytest.mark.parametrize(
    "lines, message",
    [
        (["0-1: gene1 gene2 1e-5\n"], "before an alignment header"),
        (["## Alignment 0: score=1\n", "not a pair\n"], "Malformed"),
        (["## Alignment 0: score=1\n", "0-1: gene1 gene2 nope\n"], "Invalid E-value"),
    ],
)
def test_rejects_malformed_records(lines, message):
    with pytest.raises(ValueError, match=message):
        parse_collinearity_lines(lines)
