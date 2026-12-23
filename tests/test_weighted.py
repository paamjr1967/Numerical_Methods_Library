import math,unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate,default_params
from weighted import patterson

def run(k,**p):
    return calculate(k,{**default_params(k),**p})

class Weighted(unittest.TestCase):
    def test_pi(self):
        self.assertAlmostEqual(run('dqaws',beta=-.5)['summary']['Integral'],math.pi,places=12)
    def test_logs(self):
        for mode,expected in [(2,-1),(3,-1),(4,2-math.pi**2/6)]:
            v=run('dqawse',alpha=0,mode=mode)
            self.assertAlmostEqual(v['summary']['Integral'],expected,places=12)
    def test_shift(self):
        v=run('dqaws',a=2,b=6,mode=2)
        self.assertAlmostEqual(v['summary']['Integral'],4*(math.log(4)-2),places=12)
    def test_pole(self):
        for c in (.25,1.5,-1):
            v=run('dqawc',c=c,f='1')
            self.assertAlmostEqual(v['summary']['Integral'],math.log(abs((1-c)/c)),places=11)
    def test_odd(self):
        self.assertAlmostEqual(run('dqc25c',f='1')['summary']['Integral'],0,places=12)
    def test_adaptive(self):
        v=run('dqawce',f='cos(60*(x-0.5))',c=.5)
        self.assertAlmostEqual(v['summary']['Integral'],0,places=11)
        w=run('dqawce',f='(x-0.5)*cos(100*x)',c=.5)
        self.assertGreater(len(w['rows']),1)
        self.assertAlmostEqual(w['summary']['Integral'],math.sin(100)/100,places=10)
    def test_panel(self):
        self.assertAlmostEqual(run('dqc25s')['summary']['Integral'],math.sqrt(2),places=12)
    def test_moments(self):
        v=run('dqmomo',alpha=0,beta=0)['rows']
        self.assertEqual(v[0],[0,2,2,-2,-2])
        for j,a,b,c,d in v:
            self.assertAlmostEqual(a,(-1)**j*b)
            self.assertAlmostEqual(c,(-1)**j*d)
    def test_nested(self):
        for freq,n in [(1,21),(22,43),(40,87)]:
            seen=[]
            def f(x):
                seen.append(x)
                return math.sin(freq*x)
            v,e,count=patterson(f,0,1,1e-10,1e-10,2.22e-16)
            self.assertEqual((count,len(seen),len(set(seen))),(n,n,n))
            self.assertAlmostEqual(v,(1-math.cos(freq))/freq,places=13)
    def test_limit(self):
        self.assertFalse(run('dqng',f='sqrt(x)',atol=1e-12,rtol=0)['summary']['Tolerance met'])
    def test_domain(self):
        for k,p in [('qawc',dict(c=0)),('qaws',dict(alpha=-1)),('qc25s',dict(r=1))]:
            with self.assertRaises(ValueError):run(k,**p)
    def test_single(self):
        self.assertAlmostEqual(run('qaws',beta=-.5)['summary']['Integral'],math.pi,places=6)
