import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'proteomics/scripts'))
from validation import validate, matrix_effects
from discovery import weighted,DEFAULT


class DiscoveryTests(unittest.TestCase):
    def setUp(self):
        td=tempfile.TemporaryDirectory()
        self.addCleanup(td.cleanup)
        self.path=Path(td.name)
        self.p=dict(input_sha256='abc',case_label='T',control_label='C',organism='hsapiens')
        self.row=dict(id='external',file='x.csv',direction=-1,scope='matched',unit='log2FC',basis='disjoint participants',
                      independence='confirmed_disjoint',type='summary',organism='hsapiens')
        self.cfg=dict(study='discovery',case='T',control='C',organism='hsapiens',cohorts=[self.row])
        self.main=pd.DataFrame(dict(gene=['X','Y'],strict=[True,True],log2FC_case_vs_control=[1,-2]))
        pd.DataFrame(dict(gene=['X','Z'],effect=[-1.2,2],se=[.2,.3])).to_csv(self.path/'x.csv',index=False)

    def run_validation(self):
        return validate(self.cfg,self.path,self.p,self.main,self.path)

    def test_direction_and_coverage(self):
        d=self.run_validation()
        self.assertEqual(d.agreement.iloc[0],1)
        self.assertTrue(np.isnan(d.agreement.iloc[1]))
        self.assertTrue(d.eligible.all())
        self.row['scope']='selected'
        self.assertFalse(self.run_validation().eligible.any())

    def test_duplicates(self):
        for kwargs in [dict(id='Discovery'),dict(organism='mouse'),dict(direction=0),dict(independence='unknown')]:
            self.cfg['cohorts']=[dict(self.row,**kwargs)]
            with self.assertRaises(ValueError):
                self.run_validation()
        self.cfg['cohorts']=[self.row,dict(self.row,id='copy')]
        with self.assertRaises(ValueError):
            self.run_validation()

    def test_meta_analysis(self):
        pd.DataFrame(dict(gene=['X'],effect=[-1.2],se=[.2])).to_csv(self.path/'y.csv',index=False)
        self.cfg['cohorts'].append(dict(self.row,id='second',file='y.csv'))
        self.run_validation()
        r=pd.read_csv(self.path/'meta_analysis.csv').iloc[0]
        self.assertAlmostEqual(r.effect,1.2)
        self.assertAlmostEqual(r.tau2,0)

    def test_matrix(self):
        m=pd.DataFrame(dict(unit=list('abcdef'),arm=[0]*3+[1]*3,X=[1,2,3,3,4,5]))
        self.assertAlmostEqual(matrix_effects(m).effect.iloc[0],2)
        m.loc[5,'unit']='a'
        with self.assertRaises(ValueError):
            matrix_effects(m)

    def test_missing_is_not_zero(self):
        f=pd.DataFrame([{**dict.fromkeys(DEFAULT,np.nan),'stat':.8}])
        score,coverage=weighted(f,DEFAULT)
        self.assertAlmostEqual(score.iloc[0],80)
        self.assertAlmostEqual(coverage.iloc[0],.2)
        with self.assertRaises(ValueError):
            weighted(f,dict(DEFAULT,robust=-3))
