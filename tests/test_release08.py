"""Cross-checks for the FFTPACK, B-spline, complex, IVP and integral adapters."""
from pathlib import Path
import math, cmath, sys, unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml, fourier as ft, complex_ops as co, bspline as bs

def run(key,**p):
    return nml.calculate(key,{**nml.default_params(key),**p})

class Transforms(unittest.TestCase):
    def test_complex(self):
        rng=np.random.default_rng(1007)
        for n in (1,2,3,4,7,11,15,25,60,127,512,2048):
            x=rng.normal(size=n)+1j*rng.normal(size=n)
            z=ft.fft(x)
            np.testing.assert_allclose(z,np.fft.fft(x),atol=2e-12)
            np.testing.assert_allclose(ft.fft(z,1)/n,x,atol=2e-13)

    def test_packing(self):
        for n in range(1,32):
            x=np.random.default_rng(n).normal(size=n)
            z=ft.real_transform('RFFTF',x)
            ref=np.fft.rfft(x)
            np.testing.assert_allclose(z[1::2],ref[1:].real,atol=2e-13)
            np.testing.assert_allclose(z[2::2],ref[1:(n+1)//2].imag,atol=2e-13)
            np.testing.assert_allclose(ft.real_transform('RFFTB',z)/n,x,atol=2e-13)
            np.testing.assert_allclose(ft.synthesis(ft.analysis(x),n),x,atol=2e-13)

    def test_quarter_wave(self):
        for n in (1,2,3,8,9,17):
            x=np.arange(1.,n+1)
            k=np.arange(n)
            t=np.outer(2*k+1,k)*np.pi/(2*n)
            c=2*np.cos(t)@x-x[0]
            s=2*np.sin(np.outer(2*k+1,k+1)*np.pi/(2*n))@x-(-1.)**k*x[-1]
            for name,v in [('COSQ',c),('SINQ',s)]:
                z=ft.real_transform(name+'F',x)
                np.testing.assert_allclose(z,v,atol=2e-12)
                np.testing.assert_allclose(ft.real_transform(name+'B',z)/(4*n),x,atol=2e-12)

    def test_self_inverse(self):
        for n in [2,3,4,5,10,31]:
            x=np.random.default_rng(n).normal(size=n)
            for op,k in [('SINT',2*n+2),('COST',2*n-2)]:
                np.testing.assert_allclose(ft.real_transform(op,ft.real_transform(op,x))/k,x,atol=1e-13)
        with self.assertRaises(ValueError):run('cost',data=[[1]])
        with self.assertRaises(ValueError):run('ezfftb',data=[[0,1],[1,0],[0,0]])

class Splines(unittest.TestCase):
    def test_basis(self):
        for k in range(1,8):
            t=np.array([0.]*k+[.2,.7]+[1.]*k)
            for x in (0,.1,.2,.65,.7,1):
                b=bs.basis(t,k,x)
                self.assertAlmostEqual(sum(b),1)
                self.assertGreaterEqual(min(b),0)
                for d in range(1,min(3,k)):
                    self.assertAlmostEqual(sum(bs.value(t,k,np.eye(len(b)),x,d)),0,places=10)

    def test_polynomial(self):
        for x in [0,.25,.7,1]:
            for d,y in enumerate([x**3,3*x*x,6*x,6]):
                self.assertAlmostEqual(run('dbvalu',x=x,d=d)['summary']['Value'],y)
                self.assertAlmostEqual(run('dppval',x=x,d=d)['summary']['Value'],y)
        for k in ['dbsqad','dppqad']:
            self.assertAlmostEqual(run(k,a=1,b=.5)['summary']['Integral'],-.234375)

    def test_cubic(self):
        for key in ['dbint4','bint4']:
            p=run(key,ld=1,lv=0,rd=2,rv=6)
            t=np.array([r[0] for r in p['rows']])
            c=np.array([r[1] for r in p['rows'] if r[1] is not None])
            for x in np.linspace(0,1,21): self.assertAlmostEqual(bs.value(t,4,c,x),x**3,places=5)
            self.assertAlmostEqual(bs.integrate_pp(bs.pieces(t,4,c),0,1),.25,places=6)

    def test_intervals(self):
        for x,i,flag in [(-1,1,-1),(0,1,0),(.25,2,0),(1,4,1)]:
            self.assertEqual(run('dintrv',x=x)['summary'],{'Left index':i,'Flag':flag})
        with self.assertRaises(ValueError):run('dbintk',points=[[0,1],[0,2],[.5,1],[1,1]])
        with self.assertRaises(ValueError):run('dbvalu',x=1.2)
        with self.assertRaises(ValueError):run('dbspvn',knots=[[0],[1]])

    def test_discontinuous_pieces(self):
        t=np.array([0.,0.,.5,.5,1.,1.])
        c=np.array([0.,1.,3.,5.])
        np.testing.assert_allclose(bs.pieces(t,2,c),[[0,.5,0,2],[.5,1,3,4]])
        self.assertEqual(bs.value(t,2,c,.5),3.)
        self.assertAlmostEqual(bs.integrate(t,2,c,0,1),2.25)
