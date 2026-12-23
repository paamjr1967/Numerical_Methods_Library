import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate
from reductions import reduce_matrix

def call(k,a,**kw):
    r=calculate(k,dict(A=a,**kw))
    v=np.array(r['rows'])
    return v[:,::2]+1j*v[:,1::2] if r['columns'][0]=='Re 1' else v

class Reductions(unittest.TestCase):
    def test_random(self):
        rng=np.random.default_rng(25)
        for n in (1,2,7,20):
            x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
            for elim in (True,False):
                h,q=reduce_matrix(x,elim)
                np.testing.assert_allclose(x@q,q@h,atol=1e-11)
                self.assertFalse(np.any(np.tril(h,-2)))
    def test_hermitian(self):
        rng=np.random.default_rng(54)
        x=rng.normal(size=(12,12))+1j*rng.normal(size=(12,12))
        a=x+x.conj().T
        h,q=reduce_matrix(a,tri=True)
        np.testing.assert_allclose(a@q,q@h,atol=1e-12)
        np.testing.assert_allclose(q.conj().T@q,np.eye(12),atol=1e-12)
        self.assertTrue(np.all(h.diagonal(-1)>=0))
    def test_pipeline(self):
        a=[[4,1,2],[1,3,1],[2,1,5]]
        t=call('tred1',a,part=0)[:,:2]
        v=call('tql2',t,part=1)
        w=call('tql1',t)[:,0]
        b=call('trbak1',a,B=v)
        np.testing.assert_allclose(a@b,b*w,atol=1e-6)
    def test_packed(self):
        a=[[2,'1i'],['-1i',4]]
        np.testing.assert_allclose(call('htridi',a,part=1),call('htrid3',[[2],['1i'],[4]],part=1))
    def test_band(self):
        a=[[1,2],[2,3]]
        np.testing.assert_allclose(call('bandr',a,width=1,part=0),call('tred3',[[1],[2],[3]],part=0))
    def test_invalid(self):
        with self.assertRaises(ValueError):call('htridi',[[1,'1i'],['1i',3]],part=0)
        with self.assertRaises(ValueError):call('bandr',[[1,2],[2,3]],width=0,part=0)
    def test_pivot(self):
        a=[[2,1,0],[0,2,1],[4,2,1]]
        q=call('eltran',a)
        np.testing.assert_allclose(a@q,q@call('elmhes',a,part=0))
    def test_complex_back(self):
        a=[[1,2,3],['1i',2,0],[2,3,4]]
        for red,back in [('comhes','combak'),('corth','cortb')]:
            np.testing.assert_allclose(call(red,a,part=1),call(back,a,B=np.eye(3)))
    def test_orthogonal(self):
        a=[[1,0,3],[1,2,0],[2,3,4]]
        q=call('ortran',a)
        np.testing.assert_allclose(q.T@q,np.eye(3),atol=1e-14)
        np.testing.assert_allclose(call('ortbak',a,B=np.eye(3)),q)
    def test_singleton(self):
        np.testing.assert_equal(call('tred1',[[8]],part=0),[[0,8,0]])
