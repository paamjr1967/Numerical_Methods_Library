import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate

def run(k,**kw):return calculate(k,kw)
def vector(k,**kw):return np.array(run(k,**kw)['rows'])[:,1]

class Fits(unittest.TestCase):
    def test_box(self):
        v=vector('dbols',aug=[[1,0,-1],[0,1,4]],bounds=[[1,0,0],[2,0,2]])
        np.testing.assert_allclose(v,[0,2],atol=1e-12)
    def test_mixture(self):
        v=vector('dbocls',aug=[[1,0,3],[0,1,0]],bounds=[[3,0,.8],[3,0,1]],B=[[1,1,1]])
        np.testing.assert_allclose(v,[.8,.2])
    def test_inequality(self):
        v=vector('dlsei',aug=[[1,0,0],[0,1,1]],B=[[1,1,1]],C=[[1,0,.25]])
        np.testing.assert_allclose(v,[.25,.75])
    def test_no_solution(self):
        with self.assertRaises(ValueError):run('dlsei',aug=[[1,2]],B=[[1,1]],C=[[1,2]])
    def test_partial(self):
        v=vector('dwnnls',aug=[[1,0,-1],[0,1,-2]],B=[[1,1,-3]],free=1)
        np.testing.assert_allclose(v,[-3,0],atol=1e-12)
    def test_min_norm(self):
        np.testing.assert_allclose(vector('dulsia',aug=[[1,2,5]],atol=0,rtol=0),[1,2])
    def test_rank(self):
        r=run('dhfti',aug=[[1,0,1],[0,1e-9,2]],atol=1e-7)
        self.assertEqual(r['summary']['Rank'],1)
        np.testing.assert_allclose(np.array(r['rows'])[:,1],[1,0])
    def test_duplicate(self):
        a=[[1,1,2],[2,2,4],[3,3,6]]
        for k in ('dglss','sglss'):
            np.testing.assert_allclose(vector(k,aug=a),[1,1],atol=1e-6)
    def test_covariance(self):
        r=run('dcov',aug=[[1,0,1],[1,1,-2],[1,2,1]])
        np.testing.assert_allclose(r['rows'],[[5,-3],[-3,3]])
        with self.assertRaises(ValueError):run('scov',aug=[[1,1]])
    def test_band(self):
        a=np.random.default_rng(32).normal(size=(20,6))
        for i in range(20):
            a[i,:i%4]=0
            a[i,i%4+2:5]=0
        x=vector('dbndsl',aug=a,width=2)
        np.testing.assert_allclose(x,np.linalg.lstsq(a[:,:5],a[:,5],rcond=None)[0],atol=1e-12)
    def test_factor(self):
        a=np.array([[1,2,0,2],[0,3,2,3],[0,0,1,4],[1,1,0,3]])
        r=np.array(run('dbndac',aug=a,width=2)['rows'])
        np.testing.assert_allclose(r.T@r,a.T@a,atol=1e-12)
    def test_rejection(self):
        with self.assertRaises(ValueError):run('bndacc',aug=[[1,0,1,1]],width=2)
        with self.assertRaises(ValueError):run('sbols',aug=[[1,1]],bounds=[[3,2,0]])
