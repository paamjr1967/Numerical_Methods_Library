import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate
from pencils import schur_pair,generalized

class QZ(unittest.TestCase):
    def test_random(self):
        for n in [2,5,12,25]:
            a,b=np.random.default_rng(n).normal(size=(2,n,n))
            h,t,q,z,_=schur_pair(a,b)
            for u in (q,z):np.testing.assert_allclose(u.conj().T@u,np.eye(n),atol=1e-12)
            for x,y in [(a,h),(b,t)]:
                np.testing.assert_allclose(q.conj().T@x@z,y,atol=1e-12)
                self.assertFalse(np.any(np.tril(y,-1)))
            self.assertLess(generalized(a,b)[0][:,3].max(),1e-11)
    def test_previous_shifts(self):
        vals=np.array([0.,1.,-1.,.5,-.5,1.71,-2.13])
        rows,_=generalized(np.diag(vals),np.eye(7))
        np.testing.assert_allclose(rows[:,0]/rows[:,2],vals)
    def test_zero_b(self):
        rows,_=generalized(np.eye(4),np.zeros((4,4)))
        self.assertTrue(np.all(rows[:,2]==0))
    def test_repeated(self):
        rows,v=generalized(np.eye(3),np.eye(3))
        self.assertEqual(np.linalg.matrix_rank(v),3)
    def test_rank_deficient(self):
        a=np.array([[2.,1.],[3.,4.]])
        b=np.diag([1.,0.])
        rows,_=generalized(a,b)
        self.assertLess(rows[:,3].max(),1e-12)
        self.assertLess(min(rows[:,2]),1e-12)
    def test_tiny_beta(self):
        rows,_=generalized(np.eye(2),np.diag([1.,1e-15]))
        self.assertGreater(min(rows[:,2]),0)
    def test_menu(self):
        p=dict(A=[[0,-1],[1,0]],B=[[1,0],[0,1]])
        vals=np.array(calculate('qzval',p)['rows'])
        v=np.array(calculate('qzvec',p)['rows'])
        z=v[:,::2]+1j*v[:,1::2]
        np.testing.assert_allclose((p['A']@z)*vals[:,2],z*(vals[:,0]+1j*vals[:,1]),atol=1e-12)
    def test_singular_pencil(self):
        with self.assertRaises(ValueError):schur_pair(np.diag([1.,0]),np.diag([2.,0]))
