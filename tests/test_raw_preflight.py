"""Offline tests for raw-MS preflight routing; no vendor search software is invoked."""

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "proteomics" / "scripts" / "plan_raw_reprocessing.py"


class RawPreflightTest(unittest.TestCase):
    def test_dia_preflight_writes_auditable_handoff(self):
        with tempfile.TemporaryDirectory() as temp_dir:
            root = Path(temp_dir)
            raw_dir = root / "raw"
            raw_dir.mkdir()
            for name in ("case_1.raw", "case_2.raw", "case_3.raw", "control_1.raw", "control_2.raw", "control_3.raw"):
                (raw_dir / name).write_bytes(b"synthetic-ms-file")
            sheet = root / "samples.csv"
            with sheet.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=["raw_file", "sample_id", "group"])
                writer.writeheader()
                for index, name in enumerate(sorted(path.name for path in raw_dir.glob("*.raw"))):
                    writer.writerow({"raw_file": name, "sample_id": f"S{index + 1}",
                                     "group": "Case" if name.startswith("case") else "Control"})
            output = root / "preflight"
            subprocess.run([
                sys.executable, str(SCRIPT), "--raw-dir", str(raw_dir), "--out", str(output),
                "--acquisition", "DIA", "--sample-sheet", str(sheet), "--organism", "hsapiens",
                "--fasta", "reviewed_human.fasta", "--spectral-library", "library.tsv",
            ], check=True, cwd=ROOT)
            manifest = json.loads((output / "reprocessing_manifest.json").read_text(encoding="utf-8"))
            self.assertTrue(manifest["ready_for_search_execution"])
            self.assertEqual(manifest["group_counts"], {"Case": 3, "Control": 3})
            self.assertTrue((output / "raw_file_inventory.csv").exists())
            self.assertTrue((output / "diann_parameters.yaml").exists())


if __name__ == "__main__":
    unittest.main()
