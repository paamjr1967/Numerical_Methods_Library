import math, unittest, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def v(k,x,**kw):
    return calculate(k,dict(x=x,**kw))['summary']['Value']

class Relative(unittest.TestCase):
    def test_log_integral(self):
        self.assertAlmostEqual(v('dli',2),1.045163780117493,places=14)
        self.assertEqual(v('ali',0),0)
        self.assertAlmostEqual(v('dli',.5),-.378671043061088,places=14)
    def test_radians(self):
        self.assertAlmostEqual(v('dcot',math.pi/4),1)
        self.assertAlmostEqual(v('cot',-math.pi/4),-1,places=6)
    def test_remainder(self):
        self.assertAlmostEqual(v('r9atn1',0),-1/3)
        for x in (.5,-.51,1,2):
            self.assertAlmostEqual(x+x**3*v('d9atn1',x),math.atan(x),places=14)
    def test_products(self):
        self.assertAlmostEqual(v('poch',3,a=2),24)
        self.assertAlmostEqual(v('dpoch',-1,a=4),1/3)
        self.assertAlmostEqual(v('poch1',2,a=2),2.5)
        self.assertAlmostEqual(v('dpoch',.5,a=.5),1/math.sqrt(math.pi))
    def test_tiny_step(self):
        for x in (0,1e-18,-1e-18):
            self.assertAlmostEqual(v('dpoch1',x,a=1),-.5772156649015329,places=14)
    def test_domains(self):
        for k,x in [('ali',1),('dli',-1),('dcot',0)]:
            with self.assertRaises(ValueError):v(k,x)
        with self.assertRaises(ValueError):v('dpoch',-2,a=2)
