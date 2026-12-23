import unittest,sys,math,cmath
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml, complex_ops as co

def run(k,**p):
    return nml.calculate(k,{**nml.default_params(k),**p})['summary']

class Complex(unittest.TestCase):
    def test_branches(self):
        for op in ['CASIN','CACOS','CATAN','CATANH','CACOSH','CASINH','CTAN','CTANH','CCOSH','CSINH','ZLOG','ZEXP','ZSQRT']:
            for z in [complex(2.,0.),complex(2.,-0.),-2+0j,.5+.1j,-.3-2j,.01-.01j]:
                with self.subTest(op=op,z=z):
                    self.assertAlmostEqual(co.compute(op,z),getattr(cmath,op[1:].lower())(z),places=12)

    def test_special(self):
        for z in [1+1j,-2+3j,.01-.1j]:
            self.assertAlmostEqual(co.compute('CCBRT',z)**3,z)
            self.assertAlmostEqual(co.compute('CLNREL',z),cmath.log(1+z))
            self.assertAlmostEqual(co.compute('CEXPRL',z),(cmath.exp(z)-1)/z)
            self.assertAlmostEqual(co.compute('CCOT',z),1/cmath.tan(z))
            self.assertAlmostEqual(co.compute('CSROOT',z)**2,z)
        self.assertEqual(co.compute('CEXPRL',0j),1)
        self.assertEqual(co.compute('CLNREL',1e-20+0j),1e-20+0j)
        self.assertAlmostEqual(co.compute('ZDIV',1e300+1e300j,1e300-1e300j),1j)
        with self.assertRaises(ValueError): run('zdiv',wr=0,wi=0)
        with self.assertRaises(ValueError): run('zlog',re=0,im=0)

class Integrals(unittest.TestCase):
    def test_tails(self):
        for mode,f,expected in [(1,'exp(-x)',1),(-1,'exp(x)',1),(2,'exp(-x^2)',math.sqrt(math.pi))]:
            r=run('dqagie',mode=mode,f=f)
            self.assertAlmostEqual(r['Integral'],expected,places=9)
            self.assertEqual(r['Evaluations'],(30 if mode==2 else 15)*(2*r['Panels']-1))

    def test_breakpoints(self):
        for p,tol in [('',1e-5),('d',1e-10)]:
            for op in ('qagp','qagpe'):
                r=run(p+op)
                self.assertAlmostEqual(r['Integral'],2*math.sqrt(2),delta=tol)
                self.assertTrue(r['Status'].endswith('met'))
            self.assertAlmostEqual(run(p+'qags')['Integral'],2,delta=tol)
        r=run('dqagp',a=1,b=0,f='abs(x-.5)',breaks=[[.75],[.5],[.25]])
        self.assertAlmostEqual(r['Integral'],-.25)

    def test_status(self):
        self.assertEqual(run('dqags',limit=1)['Status'],'Panel limit reached')
        self.assertAlmostEqual(run('dqelg')['Extrapolate'],1)
        with self.assertRaises(ValueError): run('dqagp',breaks=[[.5],[.5]])
        with self.assertRaises(ValueError): run('dqagi',mode=0)
        with self.assertRaises(ValueError): run('dqagi',mode=2,bound=1)

class Differential(unittest.TestCase):
    def test_oscillator(self):
        for t in [math.pi/2,-math.pi/2,2*math.pi]:
            r=run('rk_system',b=t)
            self.assertAlmostEqual(r['x1'],math.cos(t),delta=1e-7)
            self.assertAlmostEqual(r['x2'],-math.sin(t),delta=1e-7)

    def test_vector(self):
        r=run('rk_system',start=[[1],[1],[0]],eqs='-x1\n-2*x2\nt',b=1.)
        np.testing.assert_allclose([r['x1'],r['x2'],r['x3']],[math.exp(-1),math.exp(-2),.5],atol=3e-8)
        with self.assertRaises(ValueError):run('rk_system',eqs='t')
        with self.assertRaises(ValueError):run('rk_system',tol=0)

    def test_initial(self):
        self.assertEqual(run('dhvnrm',v=[[3],[-5],[4]])['Infinity norm'],5)
        for key in ('hstart','dhstrt'):
            self.assertLess(run(key,b=-2)['Suggested signed step'],0)
            self.assertGreater(run(key)['Suggested signed step'],0)
