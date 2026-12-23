import unittest,sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def solve(f,k='dfzero',b=0,c=1,r=.5):
    return calculate(k,dict(f=f,b=b,c=c,r=r,re=1e-11,ae=1e-11))['summary']

class Zeros(unittest.TestCase):
    def test_fixed(self):
        for k in ('fzero','dfzero'):
            v=solve('cos(x)-x',k)
            self.assertIn(v['Flag'],[1,2])
            self.assertAlmostEqual(v['Estimate'],.7390851332151607,places=6)
    def test_trial(self):
        self.assertEqual(solve('x-0.5')['Flag'],2)
        self.assertAlmostEqual(solve('x*x-2',b=2,c=0,r=3)['Estimate'],math.sqrt(2))
    def test_absent(self):
        self.assertEqual(solve('x*x+1')['Flag'],4)
    def test_pair(self):
        for k in ('rpzero','rpqr79'):
            r=calculate(k,dict(coef=[[1],[0],[1]]))['rows']
            self.assertEqual(len(r),2)
            self.assertLess(max(t[2] for t in r),1e-10)
            self.assertAlmostEqual(min(t[1] for t in r),-1)
    def test_complex(self):
        for k in ('cpzero','cpqr79'):
            r=calculate(k,dict(coef=[[1,0],[-1,-2],[0,0]]))['rows']
            self.assertEqual(len(r),2)
            self.assertAlmostEqual(max(t[1] for t in r),2)
            self.assertAlmostEqual(min(t[1] for t in r),0)
    def test_origin(self):
        self.assertEqual(calculate('rpzero',dict(coef=[[2],[0],[0]]))['rows'],[[0,0,0]]*2)
    def test_derivatives(self):
        self.assertEqual(calculate('cpevl',dict(coef=[[1,0],[0,0],[1,0]],x=1,y=1,m=2))['rows'],[[0,1,2],[1,2,2],[2,2,0]])
    def test_bad(self):
        with self.assertRaises(ValueError):calculate('rpqr79',dict(coef=[[0],[1]]))
        with self.assertRaises(ValueError):solve('x',c=0)
