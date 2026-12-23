"""Checks against independent references and analytic identities for release 0.6."""
import math
from pathlib import Path
import sys
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml, spectral, factor, advanced_fn as fn

def run(k,**params):
    return nml.calculate(k,{**nml.default_params(k),**params})

def val(k,**params):
    return run(k,**params)['summary']['Value']

class Spectrum(unittest.TestCase):
    def setUp(self):
        rnd=np.random.default_rng(209)
        a,b=rnd.normal(size=(2,9,9))
        self.a=a+a.T
        self.b=b.T@b+np.eye(9)

    def test_reduction(self):
        out=np.array(run('tred2',A=self.a)['rows'])
        q=out[:,2:]
        t=np.diag(out[:,0])+np.diag(out[1:,1],1)+np.diag(out[1:,1],-1)
        np.testing.assert_allclose(q.T@q,np.eye(9),atol=1e-14)
        np.testing.assert_allclose(q@t@q.T,self.a,atol=1e-13)

    def test_pair(self):
        for op in ['RS','SSIEV','RSG','RSGAB','RSGBA']:
            b=self.b if op.startswith('RSG') else None
            d,v,r=spectral.solve(self.a,op,b)
            self.assertLess(max(r),1e-10)
            if op=='RSG': c=np.linalg.solve(b,self.a)
            elif op=='RSGAB': c=self.a@b
            elif op=='RSGBA': c=b@self.a
            else: c=self.a
            np.testing.assert_allclose(d,np.sort(np.linalg.eigvals(c)),atol=1e-11)
            np.testing.assert_allclose(c@v,v*d,atol=1e-10)

    def test_tridiagonal(self):
        a=np.diag([2.]*8)-np.eye(8,k=1)-np.eye(8,k=-1)
        ref=2-2*np.cos(np.arange(1,9)*math.pi/9)
        for key in ['imtql1','imtql2']:
            np.testing.assert_allclose(np.array(run(key,A=a)['rows'])[:,0],ref,atol=1e-14)

    def test_multiplicities(self):
        for a in [np.eye(5),np.zeros((3,3)),np.array([[-2.]]),np.ones((4,4))]:
            d,v,r=spectral.solve(a,'RS')
            np.testing.assert_allclose(v.T@v,np.eye(len(a)),atol=1e-13)
            np.testing.assert_allclose(d,np.linalg.eigvalsh(a),atol=1e-13)

    def test_reduced_and_back(self):
        l=np.linalg.cholesky(self.b)
        for key,ref in [('reduc',np.linalg.inv(l)@self.a@np.linalg.inv(l.T)),('reduc2',l.T@self.a@l),
                        ('rebak',np.linalg.solve(l.T,self.a)),('rebakb',l@self.a)]:
            np.testing.assert_allclose(run(key,A=self.a,B=self.b)['rows'],ref,atol=1e-12)

    def test_invalid(self):
        for key,p in [('rs',dict(A=[[2,1],[0,1]])),('imtql1',dict(A=self.a)),('rsg',dict(B=[[1,2],[2,1]]))]:
            with self.assertRaises(ValueError): run(key,**p)

    def test_scaling(self):
        for t in [1e-240,1e240]:
            self.assertAlmostEqual(spectral.pythag(3*t,4*t)/t,5)
            d,v,r=spectral.solve(self.a*t,'RS')
            np.testing.assert_allclose(d/t,np.linalg.eigvalsh(self.a),atol=1e-12)

class FactorTests(unittest.TestCase):
    def test_qr(self):
        for shape in [(1,1),(5,3),(3,7),(6,6)]:
            a=np.random.default_rng(31).normal(size=shape)
            for pivot in [0,1]:
                for key in ['dqrdc','dqrfac','sqrdc','qrfac']:
                    rows=run(key,A=a,pivot=pivot)['rows']
                    m=min(shape)
                    q=np.array([row[m+2:] for row in rows[:m]]).T
                    r=np.array([row[2:m+2] for row in rows]).T
                    ix=[row[0]-1 for row in rows]
                    tol=3e-6 if not key.startswith('d') else 1e-13
                    np.testing.assert_allclose(q.T@q,np.eye(m),atol=tol)
                    np.testing.assert_allclose(q@r,a[:,ix],atol=tol)

    def test_fit(self):
        a=np.random.default_rng(25).normal(size=(20,5))
        b=np.arange(20)
        for key in ['dqrsl','sqrsl']:
            r=run(key,aug=np.column_stack([a,b]))
            x=np.array(r['rows'])[:,1]
            tol=4e-6 if key=='sqrsl' else 1e-13
            np.testing.assert_allclose(x,np.linalg.lstsq(a,b,rcond=None)[0],atol=tol)
            np.testing.assert_allclose(r['plot']['y'],b-a@x,atol=tol)
        with self.assertRaises(ValueError): run('dqrsl',aug=[[1,2,1],[2,4,1],[3,6,1]])

    def test_diagnostics(self):
        a=np.array([[.25,1.],[1.,8.]])
        b=np.array([1.,-2.])
        for key in ['sgefs','dgefs','spofs','dpofs','sgeir','spoir']:
            out=run(key,aug=np.column_stack([a,b]))
            np.testing.assert_allclose(np.array(out['rows'])[:,1],np.linalg.solve(a,b),rtol=2e-6)
            if key.endswith('fs'):
                self.assertAlmostEqual(out['summary']['Reciprocal condition (1-norm)'],1/np.linalg.cond(a,1),places=6)

    def test_positive(self):
        a=np.diag([2.,4.,6.])+np.eye(3,k=1)+np.eye(3,k=-1)
        for key in ['spodi','dpodi','sppdi','dppdi','spbdi','dpbdi']:
            out=run(key,A=a)
            info=out['summary']
            det=info['Determinant mantissa']*10**info['Power of ten']
            self.assertAlmostEqual(det,np.linalg.det(a),delta=1e-5)
            if 'pb' not in key:
                inv=np.linalg.inv(a)
                target=inv if 'po' in key else inv.T[np.tril_indices(3)].reshape(-1,1)
                np.testing.assert_allclose(out['rows'],target,rtol=2e-6)

    def test_norm(self):
        for k,t in [('denorm',1e250),('denorm',1e-250),('enorm',1e-29),('enorm',1e29)]:
            self.assertAlmostEqual(run(k,v=[[3*t],[4*t]])['summary']['Norm']/t,5,places=5)

    def test_reject(self):
        for k,p in [('dqrsl',dict(aug=[[1,2,3]])),('dpodi',dict(A=[[1,2],[2,1]])),
                    ('spbdi',dict(width=0)),('sgefs',dict(aug=[[0,1],[0,1]]))]:
            with self.assertRaises(ValueError):run(k,**p)

class Functions(unittest.TestCase):
    def test_digamma(self):
        for n in range(1,150):
            expected=math.fsum(1/i for i in range(1,n))-.5772156649015329
            self.assertAlmostEqual(val('dpsixn',n=n),expected,places=13)
            self.assertAlmostEqual(val('dpsi',x=n),expected,places=13)
        for x in [-16.4,-1.2,-.75,.1,4.3,10.1]:
            self.assertAlmostEqual(fn.psi(x+1)-fn.psi(x),1/x,places=12)
        with self.assertRaises(ValueError):val('dpsi',x=-3)

    def test_dawson(self):
        for x,v in [(0,0),(1,.5380795069127684),(2,.30134038892379197),(4,.1293480012360051),(5,.10213407442427684)]:
            self.assertAlmostEqual(fn.dawson(x),v,places=14)
            self.assertAlmostEqual(fn.dawson(-x),-v,places=14)

    def test_beta(self):
        for x in [0,.01,.2,.3,.5,.79,.8,.999,1]:
            self.assertAlmostEqual(fn.betai(x,.5,.5),2*math.asin(math.sqrt(x))/math.pi,places=12)
            self.assertAlmostEqual(fn.betai(x,2.,3.),6*x*x-8*x**3+3*x**4,places=12)
            self.assertAlmostEqual(fn.betai(x,3.5,7.2)+fn.betai(1-x,7.2,3.5),1,places=12)
        self.assertAlmostEqual(fn.betai(.5,10000.,10000.),.5,places=10)
        with self.assertRaises(ValueError):val('dbetai',x=1.1)

    def test_exp(self):
        for x in [-5,-.5,-1e-18,0,.5,3,709]:
            self.assertTrue(math.isclose(val('dexprl',x=x),math.expm1(x)/x if x else 1,rel_tol=1e-13))

    def test_angles_pack(self):
        for i in range(-8,9):
            self.assertEqual(val('dsindg',x=i*90),[0,1,0,-1][i%4])
            self.assertEqual(val('dcosdg',x=i*90),[1,0,-1,0][i%4])
            self.assertEqual(val('d9pak',x=-.75,n=i),-.75*2**i)
