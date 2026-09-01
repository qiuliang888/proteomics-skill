"""Offline smoke test for the public two-group workflow."""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "proteomics" / "scripts" / "run_proteomics_matrix.py"
FIXTURES = Path(__file__).resolve().parent / "fixtures"


class EndToEndWorkflowTest(unittest.TestCase):
    def test_synthetic_two_group_report(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            output = Path(temp_dir) / "result"
            command = [
                sys.executable, str(SCRIPT),
                "--input", str(FIXTURES / "protein_matrix.csv"),
                "--metadata", str(FIXTURES / "sample_metadata.csv"),
                "--case-label", "Treatment", "--control-label", "Control",
                "--out", str(output), "--organism", "hsapiens",
                "--scientific-question", "Synthetic workflow test",
                "--report-language", "en",
                "--skip-enrichment",
            ]
            subprocess.run(command, check=True, cwd=ROOT)
            self.assertTrue((output / "report.html").exists())
            self.assertIn("Quantitative Proteomics Report", (output / "report.html").read_text(encoding="utf-8"))
            self.assertTrue((output / "tables" / "all_tested_proteins.csv").exists())
            self.assertTrue((output / "figures" / "09_volcano_strict.png").exists())


if __name__ == "__main__":
    unittest.main()
