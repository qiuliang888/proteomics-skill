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




class MatrixSafetyTest(unittest.TestCase):
    def setUp(self):
        import pandas as pd
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.meta = pd.read_csv(FIXTURES / "sample_metadata.csv")
        self.matrix = pd.read_csv(FIXTURES / "protein_matrix.csv")

    def analyze(self, scale="linear"):
        self.meta.to_csv(self.root / "meta.csv", index=False)
        self.matrix.to_csv(self.root / "input.csv", index=False)
        return subprocess.run([
            sys.executable, str(SCRIPT), "--input", str(self.root / "input.csv"),
            "--metadata", str(self.root / "meta.csv"), "--case-label", "Treatment",
            "--control-label", "Control", "--out", str(self.root / scale),
            "--scientific-question", "Synthetic test", "--input-scale", scale,
            "--skip-enrichment"], capture_output=True, text=True)

    def test_design_errors(self):
        for key, values, error in [
            ("patient_id", list("abcabc"), "Repeated patient_id"),
            ("batch", list("aaabbb"), "confounded"),
            ("sample_id", list("aabcde"), "Duplicate sample_id"),
        ]:
            with self.subTest(key=key):
                self.meta[key] = values
                run = self.analyze()
                self.assertNotEqual(run.returncode, 0)
                self.assertIn(error, run.stderr)
                del self.meta[key]

    def test_unequal_group_thresholds(self):
        import pandas as pd
        self.meta.loc[len(self.meta)] = ["Control_4", "Control"]
        self.meta.loc[len(self.meta)] = ["Treatment_4", "Treatment"]
        self.meta.loc[len(self.meta)] = ["Treatment_5", "Treatment"]
        for name in ("Control_4", "Treatment_4", "Treatment_5"):
            self.matrix[name] = self.matrix[name.split("_")[0] + "_1"] * 1.01
        self.matrix.loc[0, ["Treatment_4", "Treatment_5"]] = 0
        self.matrix.loc[1, "Control_4"] = 0
        run = self.analyze()
        self.assertEqual(run.returncode, 0, run.stderr[-1000:])
        out = self.root / "linear"
        genes = pd.read_csv(out / "tables/all_tested_proteins.csv").gene.tolist()
        self.assertNotIn("COL1A1", genes)
        self.assertIn("VIM", genes)
        self.assertIn("实验组至少检出 4 例，对照组至少检出 3 例", (out / "report.html").read_text())

    def test_scale_equivalence(self):
        import numpy as np
        import pandas as pd
        cols = self.meta.sample_id.tolist()
        self.matrix[cols] = self.matrix[cols] / 100
        self.matrix.loc[len(self.matrix)] = ["CONST", "FIXED"] + [1] * 6
        results = []
        for scale in ("linear", "log2"):
            if scale == "log2":
                self.matrix[cols] = np.log2(self.matrix[cols])
            run = self.analyze(scale)
            self.assertEqual(run.returncode, 0, run.stderr[-1500:])
            tables = self.root / scale / "tables"
            self.assertIn("zero_variance_both_groups", (tables / "excluded_proteins_and_reasons.csv").read_text())
            frame = pd.read_csv(tables / "all_tested_proteins.csv").set_index("gene").sort_index()
            self.assertEqual(len(frame), 6)
            self.assertTrue(frame.fdr_bh.notna().all())
            results.append(frame)
        pd.testing.assert_frame_equal(*results, check_exact=False, atol=1e-10)


if __name__ == "__main__":
    unittest.main()
