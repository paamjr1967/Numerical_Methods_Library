import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def fit(eps):
    return calculate('dpolft',dict(data=[[x,2*x+(-1)**x*.1,1] for x in range(20)],degree=6,eps=eps))['summary']

def quad(name,**kw):
    p=dict(f='x',a=0,b=1,d=0,tol=1e-9)
    if 'b' in name:p.update(order=3,knots=[[i] for i in [0,0,0,1,1,1]],coef=[[0],[0],[1]])
    else:p.update(pieces=[[0,1,0,0,2,0]])
    return calculate(name,{**p,**kw})['summary']['Integral']

class Release17(unittest.TestCase):
    def test_f(self):
        self.assertEqual(fit(-.05)['Selected degree'],1)
    def test_rms(self):
        self.assertEqual(fit(.11)['Selected degree'],1)
        self.assertEqual(fit(.001)['Selection'],'Target missed')
    def test_fixed(self):
        self.assertEqual(fit(0)['Selected degree'],6)
    def test_quadratic(self):
        s=calculate('polfit',dict(data=[[x,x*x,1] for x in range(9)],degree=5,eps=1e-6))
        self.assertEqual(s['summary']['Selected degree'],2)
    def test_product(self):
        for k in ('dbfqad','dpfqad','dbsgq8','dppgq8'):
            self.assertAlmostEqual(quad(k),.25)
    def test_derivative(self):
        for k in ('bfqad','pfqad'):
            self.assertAlmostEqual(quad(k,d=1,a=1,b=0),-2/3,places=6)
    def test_spans(self):
        self.assertAlmostEqual(quad('dpfqad',pieces=[[0,.5,1,0,0,0],[.5,1,2,0,0,0]]),.875)
    def test_bounds(self):
        with self.assertRaises(ValueError):quad('dbfqad',a=-1)
        with self.assertRaises(ValueError):quad('ppgq8',pieces=[[0,.5,1,0,0,0],[.5,1,2,0,0,0]])
