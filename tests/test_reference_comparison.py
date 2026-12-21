from __future__ import annotations

import hashlib
import json
import sys
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from compare_reference import compare, main, read_aliases

\n\ndef rows(items):
    return [{"gene_id": g, "family_id": f} for g, f in items]

\n\ndef test_pair_metrics_and_denominators():
    r = compare(rows([("g1","F1"),("g2","F2"),("g3","F3")]), rows([("g1","F1"),("g2","F2"),("g4","F4")]))
    assert r["counts"]["true_positive_pairs"] == 2
    assert r["counts"]["false_positive_pairs"] == r["counts"]["false_negative_pairs"] == 1
    assert r["metrics"]["f1"] == 2/3

\n\ndef test_explicit_aliases_collapse_isoform_aliases():
    r = compare(rows([("g.1","F"),("g.2","F")]), rows([("g","F")]), {"g.1":"g","g.2":"g"})
    assert r["counts"]["predicted_pairs_total"] == 1
    assert r["metrics"]["f1"] == 1.0

\n\ndef test_one_to_many_family_membership_is_retained():
    r = compare(rows([("g1","F1"),("g1","F2"),("g2","F3")]), rows([("g1","F1"),("g1","F2"),("g2","F3")]))
    assert r["ambiguous_gene_ids"] == []
    assert r["counts"]["true_positive_pairs"] == 3
    assert r["counts"]["predicted_pairs_evaluated"] == 3

\n\ndef test_isoforms_preserved_without_opt_in():
    r = compare(rows([("g.1","F"),("g.2","F")]), rows([("g","F")]))
    assert r["counts"]["false_positive_pairs"] == 2
    assert r["counts"]["false_negative_pairs"] == 1

\n\ndef test_conflicting_aliases_rejected(tmp_path):
    p=tmp_path/"a.tsv"; p.write_text("alias\tcanonical_id\nx\ta\nx\tb\n")
    try: read_aliases(p); assert False
    except ValueError as e: assert "multiple canonical IDs" in str(e)

\n\ndef test_cli_checksum_and_json_output(tmp_path):
    p=tmp_path/"p.tsv"; ref=tmp_path/"r.tsv"; out=tmp_path/"out.json"
    p.write_text("gene_id\tfamily_id\ng1\tF1\n"); ref.write_text("gene_id\tfamily_id\ng1\tF1\n")
    digest=hashlib.sha256(ref.read_bytes()).hexdigest()
    assert main(["--predictions",str(p),"--reference",str(ref),"--reference-sha256",digest,"--output",str(out)]) == 0
    assert json.loads(out.read_text())["metrics"]["f1"] == 1.0
    assert main(["--predictions",str(p),"--reference",str(ref),"--reference-sha256","0"*64,"--output",str(out)]) == 2


def test_f1_is_null_when_one_metric_denominator_is_empty():
    r = compare(rows([("g1", "F1")]), [])
    assert r["metrics"]["precision"] == 0.0
    assert r["metrics"]["recall"] is None
    assert r["metrics"]["f1"] is None
