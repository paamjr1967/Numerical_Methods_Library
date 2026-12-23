import math,cmath,unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def value(k,z,w=None):
    p=dict(re=z.real,im=z.imag)
    if w is not None:p.update(wr=w.real,wi=w.imag)
    s=calculate(k,p)['summary']
    return complex(s['Real'],s['Imaginary'])

class ComplexGamma(unittest.TestCase):
    def test_gamma(self):
        z=-.25+.75j
        self.assertAlmostEqual(value('cgamma',z+1),z*value('cgamma',z),places=6)
        self.assertAlmostEqual(value('cgamma',.5),math.sqrt(math.pi),places=6)
    def test_reciprocal(self):
        self.assertEqual(value('cgamr',-3),0)
        self.assertAlmostEqual(value('cgamma',1j)*value('cgamr',1j),1,places=6)
    def test_log(self):
        z=-1.25+1j
        self.assertAlmostEqual(cmath.exp(value('clngam',z)),value('cgamma',z),places=6)
    def test_psi(self):
        z=1+.5j
        self.assertAlmostEqual(value('cpsi',1),-.5772156649015329,places=6)
        self.assertAlmostEqual(value('cpsi',z+1)-value('cpsi',z),1/z,places=6)
    def test_beta(self):
        z=2+.25j
        self.assertAlmostEqual(value('cbeta',z,1),1/z,places=6)
        self.assertAlmostEqual(cmath.exp(value('clbeta',z,1)),1/z,places=6)
    def test_reject(self):
        with self.assertRaises(ValueError):value('cgamma',-2)
        with self.assertRaises(ValueError):value('cbeta',-2,1)
