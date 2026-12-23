import unittest,sys,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate

def col(v):return [[i] for i in v]
def z(k,**p):return np.array(calculate(k,p)['rows'])@[1,1j]

class VectorBand(unittest.TestCase):
    def test_norm(self):
        for h in (1e-270,1e270):
            self.assertAlmostEqual(calculate('dnrm2',dict(x=col([3*h,4*h])))['summary']['Norm']/h,5)
        self.assertEqual(calculate('scnrm2',dict(x=col(['3+4i'])))['summary']['Norm'],5)
    def test_rotate(self):
        for a,b in [(0,2j),(3+1j,2-4j)]:
            p=dict(x=col([a,b]))
            s,r=z('crotg',**p)
            c=calculate('crotg',p)['summary']['Cosine']
            self.assertLess(abs(c*a+s*b-r),1e-6)
            self.assertLess(abs(-s.conjugate()*a+c*b),1e-6)
    def test_dot(self):
        self.assertEqual(calculate('sdsdot',dict(x=col([1e8,1,-1e8]),y=col([1]*3),bias=3))['summary']['Value'],4)
    def test_swap(self):
        self.assertEqual(calculate('iswap',dict(x=[[1]],y=[[2]]))['rows'],[[2,1]])
        with self.assertRaises(ValueError):calculate('icopy',dict(x=[[1.1]]))
    def test_scale(self):
        np.testing.assert_allclose(z('cscal',x=[[2j]],alpha=[[1j]]),[-2])
    def test_hermitian(self):
        p=dict(x=col([1,2j]),y=col([1,3]),alpha=[[1j]],beta=[[2]])
        a=z('chpmv',A=col([2,1j,3]),**p)
        np.testing.assert_allclose(a,z('chbmv',A=[[2,1j],[-1j,3]],upper=1,**p))
        np.testing.assert_allclose(a,[2,1])
    def test_updates(self):
        p=dict(A=col([0,0,0]),x=col([1,2j]))
        np.testing.assert_allclose(z('chpr',scale=2,**p),[2,-4j,8])
        np.testing.assert_allclose(z('chpr2',alpha=[[1]],y=p['x'],**p),[2,-4j,8])
    def test_roundtrip(self):
        for family in ('ctb','ctp'):
            for op in range(3):
                p=dict(A=col([2,1j,3]),op=op,unit=0)
                if family=='ctb':p.update(A=[[2,1j],[0,3]],upper=1)
                b=z(family+'mv',x=col([1j,2]),**p)
                np.testing.assert_allclose(z(family+'sv',x=col(b),**p),[1j,2])
    def test_general(self):
        np.testing.assert_allclose(z('cgbmv',A=[[1,2,0],[0,3,4]],upper=1,lower=0,op=1,x=col([1,2]),y=col([0]*3),alpha=[[1]],beta=[[0]]),[1,8,8])
    def test_zero(self):
        with self.assertRaises(ValueError):z('ctpsv',A=[[0]],op=0,unit=0,x=[[1]])
