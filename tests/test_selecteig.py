import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate
from selecteig import balance

def rows(k,**p):return np.array(calculate(k,p)['rows'])

class SelectEig(unittest.TestCase):
    def test_bounds(self):
        r=rows('bisect',tri=[[0,2],[1,2]],a=1,b=3,tol=0)
        np.testing.assert_allclose(r,[[1,1]])
    def test_repeat(self):
        r=rows('tsturm',tri=[[0,2],[0,2],[0,3]],a=2,b=3,tol=0)
        np.testing.assert_allclose(r[:,2:]@r[:,2:].T,np.eye(2),atol=1e-12)
    def test_empty(self):
        self.assertEqual(rows('bisect',tri=[[0,1]],a=2,b=3,tol=0).size,0)
    def test_random(self):
        rng=np.random.default_rng(26)
        for n in (3,8,21):
            d,e=rng.normal(size=n),rng.normal(size=n-1)
            t=np.diag(d)+np.diag(e,1)+np.diag(e,-1)
            r=rows('tridib',tri=np.column_stack([np.r_[0,e],d]),first=2,last=n,tol=0)
            np.testing.assert_allclose(r[:,1],np.linalg.eigvalsh(t)[1:],atol=1e-12)
    def test_inverse(self):
        r=rows('tinvit',tri=[[0,2],[1,2],[1,2]],first=1,last=3,tol=0)
        self.assertLess(max(r[:,1]),1e-10)
    def test_blocks(self):
        r=rows('imtqlv',tri=[[0,2],[1,2],[0,2]])
        np.testing.assert_allclose(r,[[1,1],[2,2],[3,1]])
    def test_complex(self):
        a=np.array([[2,1j*2048,3],[1,2,0],[0,0,4]])
        b,p,d,_,_=balance(a)
        q=np.eye(3)[:,p]*d
        np.testing.assert_allclose(a@q,q@b)
        np.testing.assert_allclose(np.sort_complex(np.linalg.eigvals(a)),np.sort_complex(np.linalg.eigvals(b)))
    def test_back(self):
        a=[[1,1024,0],[1,2,0],[0,0,4]]
        b=rows('balanc',A=a,part=0)
        w,v=np.linalg.eig(b)
        z=rows('balbak',A=a,B=v)
        np.testing.assert_allclose(a@z,z*w,atol=1e-11)
    def test_permutation(self):
        a=[[1,0,0],[4,2,3],[2,1,2]]
        p=rows('balanc',A=a,part=1)
        self.assertEqual(p[-1,0],1)
    def test_invalid(self):
        with self.assertRaises(ValueError):rows('bisect',tri=[[0,1]],a=3,b=1,tol=0)
        with self.assertRaises(ValueError):rows('tinvit',tri=[[0,1]],first=1,last=2,tol=0)
