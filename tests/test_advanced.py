"""Local model checks using known differences and shuffled patient rows."""
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "proteomics/scripts/run_proteomics_matrix.py"


@unittest.skipUnless(shutil.which("Rscript") and subprocess.run(
    ["Rscript", "-e", "quit(status=!requireNamespace('limma',quietly=TRUE))"]).returncode == 0,
    "R with limma required")
class Advanced(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)
        self.meta = pd.DataFrame(dict(sample_id=list("abcdefghij"),group=["T"]*5+["C"]*5,
                                     patient_id=list("1234512345"),batch=list("aabbbbaaba")))
        self.mat = pd.DataFrame(np.random.default_rng(301).normal(8,1,(70,10)),columns=self.meta.sample_id)
        self.mat.insert(0,"Gene",["G%d"%i for i in range(70)])
        self.mat.insert(1,"Accession",["P%d"%i for i in range(70)])

    def run_model(self,*options):
        self.meta.sample(frac=1,random_state=12).to_csv(self.path/"meta.csv", index=False)
        self.mat.to_csv(self.path/"matrix.csv",index=False)
        subprocess.run([sys.executable,str(SCRIPT),"--model","limma","--case-label","T",
                        "--control-label","C","--input-scale","log2","--skip-ora",
                        "--input","matrix.csv","--metadata","meta.csv","--out","out",*options],
                       cwd=self.path,check=True)
        return pd.read_csv(self.path/"out/tables/all_tested_proteins.csv").set_index("gene")

    def test_pairs(self):
        self.mat.loc[0,["a","g"]] = np.nan
        r = self.run_model("--paired")
        self.assertNotIn("G0",r.index)
        self.assertEqual(r.loc["G1","total"],5)
        x = self.mat.iloc[1,2:].to_numpy(float)
        self.assertAlmostEqual(r.loc["G1","log2FC_case_vs_control"], np.mean(x[:5]-x[5:]))

    def test_covariates(self):
        del self.meta["patient_id"]
        self.meta["age"] = [30,42,36,39,32,45,39,41,38,36]
        r = self.run_model("--factor","batch","--numeric","age")
        design = np.column_stack([np.ones(10),self.meta.group=="T", self.meta.batch=="b",self.meta.age])
        beta = np.linalg.lstsq(design,self.mat.iloc[2,2:].to_numpy(float),rcond=None)[0]
        self.assertAlmostEqual(r.loc["G2","log2FC_case_vs_control"],beta[1])
        self.assertEqual(r.loc["G2","total"],10)

    def test_local_gsea(self):
        if subprocess.run(["Rscript","-e","quit(status=!requireNamespace('fgsea',quietly=TRUE))"]).returncode:
            self.skipTest("fgsea unavailable")
        del self.meta["patient_id"]
        self.mat.loc[:14,list("abcde")] += 4
        self.mat.loc[15:29,list("abcde")] -= 4
        self.mat.iloc[0,2] = np.nan
        (self.path/"sets.gmt").write_text("".join(
            f"set{i}\tfixture\t" + "\t".join(f"G{j}" for j in range(i,i+15))+"\n"
            for i in (0,15)))
        result = self.run_model("--gmt","sets.gmt")
        out = self.path/"out"
        gsea = pd.read_csv(out/"tables/gsea.csv").set_index("pathway")
        self.assertGreater(gsea.loc["set0","NES"],0)
        self.assertLess(gsea.loc["set15","NES"],0)
        self.assertIn("fgseaMultilevel",(out/"report.html").read_text())
        self.assertTrue((out/"figures/gsea_1.png").exists())
        self.assertEqual(result.loc["G0","grade"],"B")
        self.assertTrue((result.grade=="A").any())
        self.assertTrue((result.loc[result.grade=="A","same"]==10).all())
        self.assertTrue(result.low_tail_effect.notna().all())
