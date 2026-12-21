from pathlib import Path
import importlib.util

MODULE_PATH = Path(__file__).resolve().parents[1] / "study" / "scripts" / "evaluate_orthodb_recovery.py"
SPEC = importlib.util.spec_from_file_location("evaluate_orthodb_recovery", MODULE_PATH)
MODULE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(MODULE)


def tsv(path: Path, header: str, rows: list[str]) -> Path:
    path.write_text(header + "\n" + "\n".join(rows) + "\n", encoding="utf-8")
    return path


def fixtures(tmp_path: Path):
    pred = tsv(tmp_path / "pred.tsv",
        "prediction_id\tfamily_id\tsource_query\tworkflow_output\tparameters_json",
        ["p1\tOG1\tqueryA\tresults/run1.tsv\t{}",
         "p2\tOG1\tqueryA\tresults/run1.tsv\t{}",
         "p3\tOG2\tqueryB\tresults/run1.tsv\t{}"])
    mapping = tsv(tmp_path / "map.tsv",
        "prediction_id\tncbi_protein_accession\tmapping_status",
        ["p1\tXP_1\tcomplete_unique_sequence_match",
         "p2\tXP_2\tcomplete_unique_sequence_match",
         "p3\tXP_9\tcomplete_unique_sequence_match"])
    reference = tsv(tmp_path / "ref.tsv",
        "group_id\torthodb_gene_id\ttaxid\tncbi_protein_accession\tmapping_status",
        ["OG1\t39947_1\t39947\tXP_1\tcomplete_unique_sequence_match",
         "OG1\t39947_2\t39947\tXP_3\tcomplete_unique_sequence_match",
         "OG2\t39947_4\t39947\tXP_9\tcomplete_unique_sequence_match"])
    groups = tsv(tmp_path / "groups.tsv",
        "group_id\tqualifies\texclusion_reason",
        ["OG1\ttrue\t", "OG2\ttrue\t", "OG3\tfalse\tmissing_one_or_both_species"])
    query_reference = tsv(tmp_path / "query_reference.tsv",
        "gene_id\tfamily_id", ["queryA\tOG1", "queryB\tOG2"])
    return pred, mapping, reference, groups, query_reference


def test_per_group_and_micro_metrics_are_set_based(tmp_path):
    result = MODULE.evaluate(*fixtures(tmp_path))
    by_group = {row["family_id"]: row for row in result["per_group"]}
    assert by_group["OG1"]["tp"] == 1
    assert by_group["OG1"]["fp"] == 1
    assert by_group["OG1"]["fn"] == 1
    assert by_group["OG2"]["tp"] == 1
    assert result["summary"]["micro"]["tp"] == 2
    assert result["summary"]["micro"]["fp"] == 1
    assert result["summary"]["micro"]["fn"] == 1
    assert result["summary"]["groups_evaluated"] == 2
    assert result["summary"]["groups_excluded"] == 1


def test_unmapped_prediction_is_reported_not_counted_as_tp(tmp_path):
    pred, mapping, reference, groups, query_reference = fixtures(tmp_path)
    with pred.open("a") as handle:
        handle.write("p4\tOG1\tqueryA\tresults/run1.tsv\t{}\n")
    result = MODULE.evaluate(pred, mapping, reference, groups, query_reference)
    assert result["summary"]["unmatched_or_ambiguous_prediction_rows"] == 1
    assert result["summary"]["prediction_mapping_coverage"] == 0.75


def test_ambiguous_mapping_is_not_resolved_implicitly(tmp_path):
    pred, mapping, reference, groups, query_reference = fixtures(tmp_path)
    with mapping.open("a") as handle:
        handle.write("p1\tXP_99\tcomplete_unique_sequence_match\n")
    result = MODULE.evaluate(pred, mapping, reference, groups, query_reference)
    assert result["summary"]["ambiguous_mapping_ids"] == 1
    assert any(row["category"] == "duplicate_or_ambiguous_prediction_mapping"
               for row in result["prediction_exceptions"])
