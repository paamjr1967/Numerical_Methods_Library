import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate
from indefinite import factor,solve

def run(k,a,**p):
    return calculate(k,dict(A=a,**p))

class Indefinite(unittest.TestCase):
    def test_random(self):
        rng=np.random.default_rng(31)
        for h in (False,True):
            for n in range(2,18):
                x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
                a=x+(x.conj().T if h else x.T)
                parts=factor(a,h)
                u,d,p,_=parts
                np.testing.assert_allclose(a[p][:,p],u@d@(u.conj().T if h else u.T),atol=1e-12)
                np.testing.assert_allclose(solve(parts,np.eye(n,dtype=complex),h),np.linalg.inv(a),atol=1e-10)
    def test_block(self):
        v=run('dsifa',[[0,1],[1,0]])
        self.assertEqual([r[-1] for r in v['rows']],[2,0])
    def test_inertia(self):
        v=run('dspdi',[[0],[2],[1]])['summary']
        self.assertEqual([v[k] for k in ('Positive','Negative','Zero','Mantissa real')],[1,1,0,-4])
    def test_singular(self):
        self.assertEqual(run('ssico',[[1,1],[1,1]])['summary']['Reciprocal condition'],0)
        self.assertEqual(run('ssidi',[[0,0],[0,0]])['summary']['Zero'],2)
    def test_packed(self):
        a=run('chpsl',[[0],['2i'],[1]],rhs=[[2],[3]])
        b=run('chisl',[[0,'2i'],['-2i',1]],rhs=[[2],[3]])
        self.assertEqual(a,b)
        self.assertAlmostEqual(a['summary']['Maximum residual'],0)
    def test_complex_symmetry(self):
        v=run('cspdi',[[0],['2i'],[1]])['summary']
        self.assertAlmostEqual(v['Mantissa real'],4)
        self.assertNotIn('Positive',v)
    def test_condition(self):
        a=[[2,1,1],[1,-1,0],[1,0,3]]
        self.assertAlmostEqual(run('dsico',a)['summary']['Reciprocal condition'],1/np.linalg.cond(a,1))
    def test_invalid(self):
        with self.assertRaises(ValueError):run('chifa',[[1,'1i'],['1i',2]])
        with self.assertRaises(ValueError):run('dspfa',[[1],[2]])
    def test_scale(self):
        v=run('dsidi',[[1e200,0],[0,-2e200]])['summary']
        self.assertEqual(v['Exponent'],400)
        self.assertAlmostEqual(v['Mantissa real'],-2)
    def test_rhs(self):
        self.assertEqual(run('sspsl',[[0],[2],[1]],rhs=[[2],[3]])['rows'],[[1],[1]])
