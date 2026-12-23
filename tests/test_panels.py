import math,sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def run(k,**p):
    return calculate(k,p)['summary']

class Panels(unittest.TestCase):
    def test_irregular(self):
        x=[0,.1,.4,1,1.8,2]
        v=run('davint',points=[[i,i*i] for i in x],a=.05,b=1.95)
        self.assertAlmostEqual(v['Integral'],(1.95**3-.05**3)/3,places=14)
    def test_shift(self):
        t=1e9
        self.assertAlmostEqual(run('davint',points=[[t,0],[t+1,1],[t+2,4]],a=t,b=t+2)['Integral'],8/3)
    def test_line(self):
        self.assertEqual(run('avint',points=[[0,1],[2,5]],a=.5,b=1.5)['Integral'],3)
    def test_bad_table(self):
        for p in ([[0,0],[0,1]],[[0,1],[1,2],[2,3]],[[1,1],[0,0]]):
            with self.assertRaises(ValueError):run('davint',points=p,a=0,b=1)
    def test_exp(self):
        for k in ('dgaus8','dqnc79'):
            r=run(k,f='exp(x)',a=0,b=1,tol=1e-11)
            self.assertTrue(r['Tolerance met'])
            self.assertAlmostEqual(r['Integral'],math.expm1(1),places=12)
    def test_reverse(self):
        for k in ('gaus8','qnc79'):
            self.assertAlmostEqual(run(k,f='sin(x)',a=math.pi,b=0,tol=1e-7)['Integral'],-2,places=6)
    def test_zero(self):
        self.assertEqual(run('dqnc79',f='1/x',a=0,b=0,tol=1e-6)['Evaluations'],0)
    def test_refine(self):
        for k in ('dgaus8','dqnc79'):
            r=run(k,f='1/(1+100*x*x)',a=-1,b=1,tol=1e-9)
            self.assertGreater(r['Evaluations'],24)
            self.assertAlmostEqual(r['Integral'],math.atan(10)/5,places=9)
