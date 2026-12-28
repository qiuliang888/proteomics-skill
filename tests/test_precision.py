from pathlib import Path
import sys
import tempfile
import json
import unittest

import numpy as np
import pandas as pd

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'proteomics/scripts'))
from precision import bootstrap,miss_table,multi,design_check
from replication import random_effects,canonical,replicate
from validation import sha


class PrecisionTests(unittest.TestCase):
    def setUp(self):
        self.arm=np.array([True]*8+[False]*8)
        self.x=np.random.default_rng(6).normal(size=(32,16))
        self.base=Path(self.enterContext(tempfile.TemporaryDirectory()))

    def test_missing_diagnosis(self):
        self.x[0,:8]=np.nan
        independent=miss_table(self.x,self.arm,False)
        paired=miss_table(self.x,self.arm,True)
        self.assertLess(independent.missing_q[0],.05)
        self.assertAlmostEqual(paired.missing_p[0],2/256)
        self.assertEqual(independent.missing_p[1],1)

    def test_pair_bootstrap(self):
        self.x[:,8:]=self.x[:,:8]-2
        a=bootstrap(self.x,self.arm,True,300,12,1,np.ones(32))
        np.testing.assert_allclose(a.boot_low,2)
        np.testing.assert_allclose(a.boot_high,2)
        self.assertTrue(a.boot_agreement.eq(1).all())

    def test_independent_bootstrap(self):
        self.x[1,:2]=np.nan
        a=bootstrap(self.x,self.arm,False,500,65,1,np.ones(32))
        b=bootstrap(self.x,self.arm,False,500,65,1,np.ones(32))
        pd.testing.assert_frame_equal(a,b)
        self.assertTrue((a.boot_low<a.boot_high).all())

    def test_pool(self):
        a=random_effects([[1,1],[2,-2]],[[.1,.1],[.1,.1]])
        self.assertAlmostEqual(a.effect[0],1)
        self.assertEqual(a.I2_pct[0],0)
        self.assertGreater(a.I2_pct[1],95)
        self.assertAlmostEqual(a.effect[1],0)
        with self.assertRaises(ValueError):
            random_effects([[1,2]],[[1,0]])

    def test_history(self):
        f=canonical(pd.DataFrame(dict(symbol=['A','B'],prev_symbol=['AB|C','AB'],status=['Approved']*2)))
        self.assertEqual(f('ab'),'')
        self.assertEqual(f('C'),'A')

    def test_multigroup_and_block(self):
        ids=[f'p{i}' for i in range(16)]
        d=pd.DataFrame(dict(sample_id=ids,group=['T']*8+['C']*8,patient_id=list(range(8))*2))
        d.to_csv(self.base/'d.csv',index=False)
        x=pd.DataFrame(self.x,columns=ids)
        x.iloc[:,:8]+=1.5
        x.to_csv(self.base/'x.csv')
        opt=dict(matrix='x.csv',samples='d.csv',reference='C')
        with self.assertRaises(ValueError):
            multi(self.base,opt,lambda f:self.base/f)
        multi(self.base,dict(opt,subject='patient_id'),lambda f:self.base/f)
        fit=pd.read_csv(self.base/'multi_results.csv')
        np.testing.assert_allclose(fit.effect,self.x[:,:8].mean(1)-self.x[:,8:].mean(1)+1.5)
        self.assertTrue((self.base/'block_correlation.csv').exists())

    def test_overlap_rejection(self):
        pd.DataFrame(dict(status=['Approved'],symbol=['X'],prev_symbol=['OLD'])).to_csv(self.base/'ref.tsv',sep='\t',index=False)
        for i in ['a','b']:
            t=self.base/i/'tables'
            t.mkdir(parents=True)
            pd.DataFrame(dict(donor_id=['repeat'])).to_csv(t/'joint_samples.csv',index=False)
            pd.DataFrame(dict(gene=['X'],accession=[i],log2FC_case_vs_control=[1.2],
                standard_error=[.2],fdr_bh=[.01],strict=[True])).to_csv(t/'all_tested_proteins.csv',index=False)
            (t.parent/'analysis_parameters.json').write_text(json.dumps(dict(input_sha256=i,organism='hsapiens',
                joint_samples_sha256=sha(t/'joint_samples.csv'),case_label='T',control_label='C')))
        cfg=dict(organism='hsapiens',case='T',control='C',study='a',precision=dict(platform='A',hgnc='ref.tsv',
            context='c',replication=[dict(path='b',study='b',context='c',platform='B')]))
        with self.assertRaisesRegex(ValueError,'overlapping'):
            replicate(self.base/'a',cfg,self.base,dict(inputs={}))
