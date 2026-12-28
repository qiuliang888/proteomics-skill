import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"proteomics/scripts"))
from research import Source, network, literature, review_rows
from dashboard import layout


class EvidenceTests(unittest.TestCase):
    def test_network(self):
        source = Mock()
        source.get.return_value = ("preferredName_A\tpreferredName_B\tncbiTaxonId\tscore\tescore\tdscore\ttscore\n"
            "A\tB\t9606\t0.9\t0.1\t0\t0\nB\tA\t9606\t0.7\t0\t0\t0\n"
            "A\tB\t10090\t0.95\t0\t0\t0\nC\tB\t9606\t0.9\t0\t0\t0\n")
        edges,rejected = network(source,["A","B"],9606)
        self.assertEqual(len(rejected),2)
        self.assertEqual(len(edges),1)
        self.assertEqual(edges[0]["score"],.9)
        points = np.array(layout(["A","B"],edges))
        self.assertGreater(np.linalg.norm(points[0]-points[1]),23)

    def test_query_failure_is_not_novelty(self):
        with tempfile.TemporaryDirectory() as d:
            ev,refs = literature(Source(Path(d),False),[("AAA","A")],"disease","focus")
            review_rows(ev,refs,None)
            self.assertIsNone(ev[0]["specific"])
            self.assertIn("异常",ev[0]["priority"])

    def test_zero_and_incomplete(self):
        ev = [dict(gene="X",broad=0,specific=0,grade="A",priority="先核查别名与覆盖"),
              dict(gene="Y",broad=8,specific=1,grade="A")]
        review_rows(ev,[],None)
        self.assertIn("别名",ev[0]["priority"])
        self.assertIn("补全",ev[1]["priority"])

    def test_review(self):
        with tempfile.TemporaryDirectory() as d:
            path = Path(d)/"review.csv"
            path.write_text("gene,pmid,scope,reason\nX,1,related,context\nX,2,exclude,other\n")
            rows = [dict(gene="X",pmid=str(i)) for i in (1,2)]
            ev = [dict(gene="X",broad=2,specific=1,grade="A")]
            review_rows(ev,rows,path)
            self.assertEqual(ev[0]["exclude"],1)
            self.assertIn("专题空白",ev[0]["priority"])
            with self.assertRaises(ValueError):
                review_rows(ev,rows[:1],path)
