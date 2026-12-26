"""Regression checks for BLAST command and tabular serialization in the workflow."""
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
MODULE = ROOT / "modules" / "02_query_filtering.smk"


class BlastWorkflowRegressionTests(unittest.TestCase):
    def test_makeblastdb_commands_do_not_use_blastp_thread_option(self):
        workflow_files = sorted(
            set(ROOT.rglob("*.smk")) | set(ROOT.rglob("Snakefile"))
        )
        commands = []
        for path in workflow_files:
            for line_number, line in enumerate(path.read_text().splitlines(), 1):
                if "makeblastdb" in line and not line.lstrip().startswith("#"):
                    commands.append((path, line_number, line))

        self.assertTrue(commands, "No makeblastdb invocation found in workflow files")
        unsupported = [
            (path, line_number, line)
            for path, line_number, line in commands
            if "-num_threads" in line
        ]
        self.assertEqual(
            unsupported,
            [],
            "makeblastdb does not accept BLASTP's -num_threads option",
        )

        # The threading option remains on the BLASTP search executable itself.
        module_lines = MODULE.read_text().splitlines()
        self.assertTrue(
            any("blastp -query" in line and "-num_threads" in line
                for line in module_lines)
        )

    def test_target_rows_use_real_tab_and_newline_delimiters(self):
        text = MODULE.read_text()
        self.assertIn('line.rstrip("\\r\\n").split("\\t")', text)
        self.assertIn('out_tsv.write("\\t".join(columns) + "\\n")', text)
