import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate

def run(k,data,**p):
    return calculate(k,dict(data=data,**p))

class PointPoly(unittest.TestCase):
    def test_newton(self):
        self.assertEqual(run('dplint',[[0,1],[1,2],[3,10]])['rows'],[[0,0,1],[1,1,1],[2,3,1]])
    def test_translation(self):
        x=1e9
        r=run('dpolcf',[[x,1],[x+1,2],[x+3,10]],center=x+2)
        self.assertEqual(r['rows'],[[0,5],[1,4],[2,1]])
    def test_derivatives(self):
        r=run('dpolvl',[[2,8],[0,0],[1,1],[3,27]],center=2,order=3)
        self.assertEqual(r['rows'],[[0,8],[1,12],[2,12],[3,6]])
    def test_average(self):
        r=run('dpolft',[[0,0,1],[0,4,3]],degree=0)
        self.assertEqual(r['rows'][0][2],3)
        self.assertAlmostEqual(r['summary']['Weighted RMSE'],3**.5)
    def test_reference(self):
        x=np.arange(9.)
        y=np.cos(x)
        w=x+1
        data=np.column_stack([x,y,w]).tolist()
        root=np.sqrt(w)
        ref=np.linalg.lstsq(np.vander(x,4)*root[:,None],y*root,rcond=None)[0]
        r=run('dpcoef',data,degree=3,center=0)
        np.testing.assert_allclose([v for i,v in r['rows']],ref[::-1],atol=1e-12)
    def test_fit_derivatives(self):
        r=run('dp1vlu',[[x,x*x,1] for x in range(5)],degree=2,center=3,order=2)
        np.testing.assert_allclose([v for i,v in r['rows']],[9,6,2])
    def test_invalid(self):
        with self.assertRaises(ValueError):run('polint',[[1,2],[1,3]])
        with self.assertRaises(ValueError):run('polfit',[[1,2,0],[2,3,1]],degree=1)
        with self.assertRaises(ValueError):run('polfit',[[1,2,1],[1,3,1]],degree=1)
    def test_plot(self):
        r=run('polcof',[[0,1],[2,5]],center=0)
        self.assertEqual(r['plot']['y'][-1],5)
