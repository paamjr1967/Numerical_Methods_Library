import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate

def run(k,A,**kw):
    p=dict(A=A,upper=1)
    if k[1:3]!='pb':p['lower']=1
    if k.endswith('sl') and k!='cpbsl':p['trans']=0
    return calculate(k,{**p,**kw})

class Bands(unittest.TestCase):
    def test_pivots(self):
        rng=np.random.default_rng(99)
        for l,u in [(0,2),(2,0),(1,3),(3,1)]:
            a=np.tril(np.triu(rng.normal(size=(9,9)),-l),u)
            b=rng.normal(size=(9,1))
            packed=[[a[i,j] if 0<=j<9 else 0 for j in range(i-l,i+u+1)] for i in range(9)]
            for k,data in [('dgbsl',a),('dnbsl',packed)]:
                for t in (0,1):
                    v=run(k,data,lower=l,upper=u,rhs=b,trans=t)
                    np.testing.assert_allclose(v['rows'],np.linalg.solve(a.T if t else a,b),rtol=1e-9)
    def test_complex(self):
        a=np.array([[1j,1],[3,2j]])
        v=run('cgbsl',a.tolist(),rhs=[[2],[1]],trans=1)
        np.testing.assert_allclose(np.array(v['rows'])@[1,1j],np.linalg.solve(a.conj().T,[2,1]),atol=1e-6)
    def test_cholesky(self):
        v=run('cpbsl',[[3,'1i'],['-1i',2]],rhs=[[1],[2]])
        self.assertLess(v['summary']['Residual infinity norm'],1e-6)
    def test_det(self):
        v=run('dgbdi',[[0,4],[3,1]])['summary']
        self.assertAlmostEqual(v['Mantissa real']*10**v['Exponent'],-12)
    def test_scaled(self):
        v=run('dnbdi',[[1e210],[1e210]],upper=0,lower=0)['summary']
        self.assertEqual(v['Exponent'],420)
    def test_condition(self):
        v=run('dnbco',[[0,4,1],[1,3,0]])
        self.assertAlmostEqual(v['summary']['Reciprocal condition'],.44)
    def test_singular(self):
        self.assertEqual(run('dgbdi',[[1,1],[2,2]])['summary']['Mantissa real'],0)
        with self.assertRaises(ValueError):run('dnbfs',[[0,1,1],[2,2,0]],rhs=[[1],[2]])
    def test_padding(self):
        with self.assertRaises(ValueError):run('snbfa',[[1,1,1],[2,2,0]])
    def test_refine(self):
        v=run('snbir',[[0,3,1],[1,5,0]],rhs=[[1],[1]])['summary']
        self.assertLess(v['Residual infinity norm'],v['Initial residual'])
    def test_factors(self):
        self.assertEqual(run('dgbfa',[[1,2],[4,5]])['rows'][0][-1],2)
