import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate

def check(k,a,**kw):
    return calculate(k,dict(A=a,**kw))['summary']

class Conditioning(unittest.TestCase):
    def test_pivot(self):
        rng=np.random.default_rng(126)
        for n in range(2,14):
            a=rng.normal(size=(n,n))
            v=check('dgeco',a.tolist())
            self.assertAlmostEqual(v['Reciprocal condition'],1/np.linalg.cond(a,1),places=13)
            self.assertAlmostEqual(v['Relative image norm'],v['Reciprocal condition'],places=13)
    def test_scale(self):
        for s in (1e-210,1e210):
            self.assertAlmostEqual(check('dtrco',[[s,0],[0,s*4]])['Reciprocal condition'],.25)
    def test_singular(self):
        for k in ('sgeco','dgeco','cgeco'):
            self.assertEqual(check(k,[[1,2],[2,4]])['Reciprocal condition'],0)
    def test_near(self):
        self.assertIn('Near',check('strco',[[1,0],[0,1e-9]])['Status'])
    def test_complex(self):
        a=check('cpoco',[[4,'1+2i'],['1-2i',3]])
        b=check('cppco',[[4],['1+2j'],[3]])
        self.assertAlmostEqual(a['Reciprocal condition'],1/7)
        self.assertEqual(a,b)
    def test_bands(self):
        a=[[4,1,0],[1,4,1],[0,1,4]]
        self.assertAlmostEqual(check('dgbco',a,lower=1,upper=1)['Reciprocal condition'],check('dpbco',a,upper=1)['Reciprocal condition'])
    def test_invalid(self):
        for k,a in [('dpoco',[[1,2],[2,1]]),('dppco',[[1],[2]]),('dtrco',[[2,1],[1,2]])]:
            with self.assertRaises(ValueError):check(k,a)
        with self.assertRaises(ValueError):check('sgbco',[[1,1],[2,3]],upper=0,lower=1)
    def test_zero(self):
        self.assertEqual(check('dgeco',[[0]])['Status'],'Singular')
