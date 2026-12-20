import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))

from io import StringIO

import pytest

from blast_tabular import validate_blast_tabular


QUERY_IDS = {"queryA"}
SUBJECT_IDS = {"targetA"}
VALID_ROW = "queryA\ttargetA\t99.0\t100\t1\t0\t1\t100\t1\t100\t1e-50\t200"


def test_valid_blast_outfmt6_row_is_accepted():
    assert validate_blast_tabular(StringIO(VALID_ROW + "\n"), QUERY_IDS, SUBJECT_IDS) == 1


def test_empty_blast_output_is_valid():
    assert validate_blast_tabular(StringIO(""), QUERY_IDS, SUBJECT_IDS) == 0


def test_malformed_blast_row_is_rejected():
    with pytest.raises(ValueError, match="expected 12"):
        validate_blast_tabular(StringIO("queryA\ttargetA\t99\n"), QUERY_IDS, SUBJECT_IDS)


def test_unknown_subject_id_is_rejected():
    row = VALID_ROW.replace("targetA", "MockTarget")
    with pytest.raises(ValueError, match="unknown subject ID"):
        validate_blast_tabular(StringIO(row + "\n"), QUERY_IDS, SUBJECT_IDS)


def test_unknown_query_id_is_rejected():
    row = VALID_ROW.replace("queryA", "unknownQuery")
    with pytest.raises(ValueError, match="unknown query ID"):
        validate_blast_tabular(StringIO(row + "\n"), QUERY_IDS, SUBJECT_IDS)


def test_non_numeric_blast_field_is_rejected():
    row = VALID_ROW.replace("99.0", "not-a-number")
    with pytest.raises(ValueError, match="non-numeric"):
        validate_blast_tabular(StringIO(row + "\n"), QUERY_IDS, SUBJECT_IDS)
