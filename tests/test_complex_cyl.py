import math,cmath,unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate,default_params

def call(k,z,**params):
    return calculate(k,{**default_params(k),'re':z.real,'im':z.imag,**params})
def b(k,z,nu=0,**kw):
    r=call(k,z,start=nu,count=1,**kw)['rows'][0]
    return complex(*r[1:3])
def a(k,z,d=0,kode=1):
    s=call(k,z,derivative=d,kode=kode)['summary']
    return complex(s['Real'],s['Imaginary'])

class ComplexCyl(unittest.TestCase):
    def test_quadrants(self):
        for z in (1+.5j,1-.5j,-1+.5j,-1-.5j,1j,-1j,-1+1e-8j,-1-1e-8j):
            np.testing.assert_allclose(b('zbesk',z,.5),cmath.sqrt(math.pi/(2*z))*cmath.exp(-z),rtol=2e-14)
    def test_integer(self):
        self.assertAlmostEqual(b('zbesk',1+.5j),.30781894297405615-.2601600399489966j,places=13)
        self.assertAlmostEqual(b('zbesk',1),.4210244382407083,places=14)
    def test_half(self):
        z=2+3j
        t=cmath.sqrt(2/(math.pi*z))
        for k,w in [('zbesj',cmath.sin(z)),('zbesy',-cmath.cos(z)),('zbesi',cmath.sinh(z))]:
            self.assertAlmostEqual(b(k,z,.5),t*w,places=13)
    def test_hankel(self):
        z=1+2j
        for kind,sgn in [(1,1),(2,-1)]:
            h=b('zbesj',z)+sgn*1j*b('zbesy',z)
            self.assertAlmostEqual(b('zbesh',z,kind=kind,kode=2),h*cmath.exp(-sgn*1j*z),places=13)
    def test_modified(self):
        z=3-2j
        for n in (0,.25,2,2.00000000001):
            val=b('zbesi',z,n)*b('zbesk',z,n+1)+b('zbesi',z,n+1)*b('zbesk',z,n)
            self.assertAlmostEqual(val,1/z,places=12)
    def test_real(self):
        for k in ('besj','besy','besi','besk'):
            ref=calculate('d'+k,{**default_params('d'+k),'x':2,'start':.25})['rows'][0][1]
            self.assertAlmostEqual(b('z'+k,2,.25),ref,places=12)
    def test_airy(self):
        for z in (0,1+2j,-2+.5j,8):
            self.assertAlmostEqual(a('zairy',z)*a('zbiry',z,1)-a('zairy',z,1)*a('zbiry',z),1/math.pi,places=12)
    def test_derivative(self):
        z=.25+.5j
        for k in ('zairy','zbiry'):
            self.assertAlmostEqual(a(k,z,1),(a(k,z+1e-5)-a(k,z-1e-5))/2e-5,places=9)
    def test_scaled(self):
        z=4+1j
        t=2*z*cmath.sqrt(z)/3
        self.assertAlmostEqual(a('zairy',z,1,2),a('zairy',z,1)*cmath.exp(t))
        self.assertAlmostEqual(a('zbiry',z,0,2),a('zbiry',z)*math.exp(-abs(t.real)))
    def test_branch(self):
        self.assertAlmostEqual(b('zbesj',-1,.5),1j*b('zbesj',1,.5))
    def test_plot(self):
        r=call('cbesj',1+.5j)
        self.assertEqual(r['plot']['y'],[v[-1] for v in r['rows']])
        self.assertAlmostEqual(b('cbesj',1+.5j),b('zbesj',1+.5j),places=6)
    def test_reject(self):
        for k,z in [('zbesk',0),('cbesy',0),('zairy',11),('zbesj',13)]:
            with self.assertRaises(ValueError):call(k,z)
