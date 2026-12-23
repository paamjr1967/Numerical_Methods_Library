import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate
from pencils import reduce_pair,generalized,shifted_qr

class Pencils(unittest.TestCase):
    def test_reduction(self):
        rng=np.random.default_rng(27)
        a,b=rng.normal(size=(2,10,10))
        h,t,q,z=reduce_pair(a,b)
        np.testing.assert_allclose(q.T@a@z,h,atol=1e-13)
        np.testing.assert_allclose(q.T@b@z,t,atol=1e-13)
        for u in (q,z):np.testing.assert_allclose(u.T@u,np.eye(10),atol=1e-13)
        self.assertFalse(np.any(np.tril(t,-1)))
        self.assertFalse(np.any(np.tril(h,-2)))
    def test_finite(self):
        a=np.diag([3.,8.,15.])
        b=np.diag([1.,2.,3.])
        rows,v=generalized(a,b)
        np.testing.assert_allclose(sorted(rows[:,0]/rows[:,2]),[3,4,5])
    def test_infinite(self):
        rows,v=generalized(np.eye(2),np.diag([1.,0.]))
        self.assertEqual(min(rows[:,2]),0)
        self.assertLess(max(rows[:,3]),1e-12)
    def test_singular(self):
        with self.assertRaises(ValueError):generalized(np.zeros((2,2)),np.zeros((2,2)))
    def test_real_qr(self):
        a=np.array([[0.,-1.],[1.,0.]])
        w,v=shifted_qr(a)
        np.testing.assert_allclose(sorted(w.imag),[-1,1])
        np.testing.assert_allclose(a@v,v*w,atol=1e-12)
    def test_complex_qr(self):
        rng=np.random.default_rng(21)
        a=np.triu(rng.normal(size=(9,9))+1j*rng.normal(size=(9,9)),-1)
        w,v=shifted_qr(a)
        np.testing.assert_allclose(a@v,v*w,atol=1e-11)
    def test_inverse(self):
        v=calculate('invit',dict(A=[[0,-1],[1,0]],re=0,im=1))
        self.assertLess(v['summary']['Residual'],1e-9)
    def test_invalid(self):
        with self.assertRaises(ValueError):calculate('hqr',dict(A=[[1,0,0],[0,2,0],[1,0,3]]))
        with self.assertRaises(ValueError):calculate('cinvit',dict(A=[[1,0],[0,2]],re=4,im=0))
    def test_complex_pair(self):
        r=calculate('rgg',dict(A=[[0,-1],[1,0]],B=[[1,0],[0,1]],part=0))
        np.testing.assert_allclose(sorted(t[1]/t[2] for t in r['rows']),[-1,1])
    def test_zero(self):
        r=calculate('comqr2',dict(A=[[0,0],[0,0]],part=1))
        self.assertEqual(r['summary']['Largest residual'],0)
