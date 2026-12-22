"""Regression checks for BLAST command and tabular serialization in the workflow."""
from pathlib import Path
import unittest

MODULE = Path(__file__).resolve().parents[1] / "modules" / "02_query_filtering.smk"


class BlastWorkflowRegressionTests(unittest.TestCase):
    def test_makeblastdb_does_not_use_blastp_thread_option(self):
        lines = MODULE.read_text().splitlines()
        commands = [line for line in lines if "makeblastdb -in" in line]
        self.assertEqual(len(commands), 2)
        for command in commands:
            self.assertNotIn("-num_threads", command)
        self.assertTrue(any("blastp -query" in line and "-num_threads" in line
                            for line in lines))

    def test_target_rows_use_real_tab_and_newline_delimiters(self):
        text = MODULE.read_text()
        self.assertIn('line.rstrip("\\r\\n").split("\\t")', text)
        self.assertIn('out_tsv.write("\\t".join(columns) + "\\n")', text)
