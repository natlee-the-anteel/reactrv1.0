"""Tests for the fixed Arabidopsis–rice study configuration generator."""
from __future__ import annotations

import importlib.util
from pathlib import Path
import unittest

SCRIPT = Path(__file__).parents[1] / "scripts" / "prepare_study_config.py"
SPEC = importlib.util.spec_from_file_location("prepare_study_config", SCRIPT)
MODULE = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(MODULE)


class StudyConfigTests(unittest.TestCase):
    def test_fixed_accessions_taxids_and_discovery_policy(self):
        config = MODULE.build_config(
            {"isoform_policy": "preserve", "database_versions": {"pfam": "39.0"}},
            {"family_OG1": ">XP_1|OG1\nMAAA\n"},
        )
        self.assertEqual(config["assembly_accessions"], {
            "target": "GCF_001433935.1", "base": "GCF_000001735.4"
        })
        self.assertEqual(config["taxon_ids"], {"target": 39947, "base": 3702})
        self.assertIs(config["allow_taxon_discovery"], False)
        self.assertEqual(config["isoform_policy"], "preserve")
        self.assertEqual(config["database_versions"], {"pfam": "39.0", "orthodb": "v11.0"})

    def test_query_fasta_is_partitioned_by_stable_orthodb_family(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "queries.faa"
            path.write_text(">XP_001|OG5\nMAAA\n>XP_002|OG6\nMBBB\n")
            result = MODULE.parse_query_fasta(path)
        self.assertEqual(list(result), ["family_OG5", "family_OG6"])
        self.assertIn(">XP_001|OG5", result["family_OG5"])

    def test_duplicate_family_ids_fail_closed(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "queries.faa"
            path.write_text(">XP_001|OG5\nMAAA\n>XP_002|OG5\nMBBB\n")
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                MODULE.parse_query_fasta(path)

    def test_missing_required_input_fails_closed(self):
        import tempfile
        from argparse import Namespace
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            args = Namespace(
                base_config=root / "missing-config.yaml",
                query_fasta=root / "missing.fasta",
                dataset_manifest=root / "missing-datasets.yaml",
                checksums=root / "missing-checksums.sha256",
                orthodb_provenance=None,
            )
            with self.assertRaisesRegex(FileNotFoundError, "Required frozen study input"):
                MODULE.prepare(args)

    def test_more_than_twenty_families_fail_closed(self):
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "queries.faa"
            path.write_text("".join(f">XP_{i}|OG{i}\nMAAA\n" for i in range(21)))
            with self.assertRaisesRegex(ValueError, "at most 20"):
                MODULE.parse_query_fasta(path)


if __name__ == "__main__":
    unittest.main()
