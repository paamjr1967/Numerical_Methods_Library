import math, unittest, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

class Carlson(unittest.TestCase):
    def value(self,k,*args):
        return calculate(k,dict(zip('xyzp',args)))['summary']['Value']
    def test_pi(self):
        for k,args,f in [('rc',(0,1),.5),('rf',(0,1,1),.5),('rd',(0,1,1),.75),('rj',(0,1,1,1),.75)]:
            for prefix,tol in [('',2e-7),('d',2e-14)]:
                self.assertAlmostEqual(self.value(prefix+k,*args),math.pi*f,delta=tol)
    def test_identity(self):
        for p in (.001,2,300):
            self.assertAlmostEqual(self.value('drj',1,3,p,p),self.value('drd',1,3,p),places=12)
    def test_scale(self):
        for h in (1e-35,1e35):
            self.assertAlmostEqual(self.value('drj',h,2*h,3*h,4*h)*h**1.5,.23984809974956776,places=14)
    def test_reject(self):
        for k,args in [('rc',(1,0)),('drd',(1,1,0)),('rf',(0,0,2)),('rj',(1,2,3,0)),('drc',(-1,1))]:
            with self.assertRaises(ValueError):self.value(k,*args)
    def test_cyclic(self):
        self.assertAlmostEqual(sum(self.value('drd',*v) for v in [(1,2,3),(2,3,1),(3,1,2)]),3/math.sqrt(6))
    def test_elementary(self):
        self.assertAlmostEqual(self.value('drc',2,1),math.asinh(1),places=14)
