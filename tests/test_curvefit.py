import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
import bspline,hermite
from nml import calculate,default_params

def run(k,**p):return calculate(k,{**default_params(k),**p})
def col(k,**p):return np.array(run(k,**p)['rows'])[:,0]

class CurveFit(unittest.TestCase):
    def test_boundary_knots(self):
        for i,(l,r) in enumerate([(0,4),(-1,7),(-3,5)]):
            np.testing.assert_equal(col('dpchkt',points=[[0],[1],[4]],mode=i),[l,l,0,0,1,1,4,4,r,r])
    def test_hermite(self):
        x=np.array([0.,.2,1.,2.5,5.])
        y,d=np.sin(x),np.cos(x)
        p=np.column_stack([x,y,d])
        t=col('dpchbs',points=p,part=1)
        c=col('dpchbs',points=p)
        z=np.linspace(0,5,51)
        for j,ref in enumerate(hermite.evaluate(x,y,d,z)):
            np.testing.assert_allclose([bspline.value(t,4,c,q,j) for q in z],ref,atol=1e-12)
    def test_cubic(self):
        rows=run('dpchic',points=[[i,i**3] for i in range(5)],bc=[[4,0],[4,0]])['rows']
        np.testing.assert_allclose([rows[0][2],rows[-1][2]],[0,48],atol=1e-12)
    def test_clamp(self):
        r=run('pchic',bc=[[-1,-5],[-1,100]])['rows']
        self.assertEqual([r[0][2],r[-1][2]],[0,15])
    def test_second(self):
        r=np.array(run('dpchic',bc=[[2,2],[2,2]])['rows'])
        self.assertAlmostEqual(6-4*r[0,2]-2*r[1,2],2)
        self.assertAlmostEqual(-30+4*r[-1,2]+2*r[-2,2],2)
    def test_weights(self):
        c=col('defc',points=[[0,0,1],[1,10,2]],knots=[[0],[1]],order=1)
        self.assertAlmostEqual(c[0],2)
    def test_exact(self):
        r=np.array(run('defc',part=1)['rows'])
        np.testing.assert_allclose(r[:,1],r[:,2],atol=1e-12)
    def test_derivative(self):
        c=col('dfc',constraints=[[0,1,6],[4,5,6]])
        t=np.array([0.,0,0,2,4,4,4])
        np.testing.assert_allclose([bspline.value(t,3,c,x,1) for x in [0,4]],[1,5])
    def test_limits(self):
        c=col('dfc',constraints=[[0,2,1],[4,10,0]])
        np.testing.assert_allclose(c[[0,-1]],[2,10],atol=1e-10)
    def test_match(self):
        c=col('dfc',constraints=[[0,4,3]])
        self.assertAlmostEqual(c[0],c[-1])
    def test_infeasible(self):
        with self.assertRaises(ValueError):run('dfc',constraints=[[0,2,1],[0,1,0]])
    def test_invalid(self):
        with self.assertRaises(ValueError):run('dpchkt',points=[[1],[1]])
        with self.assertRaises(ValueError):run('efc',points=[[0,1,-1]])
