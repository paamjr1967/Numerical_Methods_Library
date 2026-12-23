import sys,unittest,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml,quad,linpack,hermite,level1,import_catalog
import numpy as np

class NumericalTests(unittest.TestCase):
    def test_registry(self):
        names={e['name'] for e in level1.inventory()['entries'] if e['status'].startswith('Adapted')}
        self.assertEqual(names,import_catalog.PORTS)
        self.assertTrue(all(k.lower() in nml.METHODS for k in names))

    def test_quadrature(self):
        for name in quad.NAMES:
            with self.subTest(name=name):
                tol=3e-6 if not name.startswith('D') else 1e-13
                if name.endswith('I'):
                    for mode in (-1,1,2):
                        f=lambda x:1/(1+abs(x))**2
                        r=quad.integrate(name,f,0,1,inf=mode)
                        self.assertAlmostEqual(r[0],2 if mode==2 else 1,delta=tol)
                else:
                    for power in range(11):
                        w=(lambda x:x*x) if name.endswith('W') else None
                        r=quad.integrate(name,lambda x:x**power,0,1,weight=w)
                        exact=1/(power+(3 if w else 1))
                        self.assertAlmostEqual(r[0],exact,delta=tol)
                        self.assertAlmostEqual(r[2],exact,delta=tol)
                        self.assertGreaterEqual(r[1],0)
                        self.assertGreaterEqual(r[3],0)

    def test_tail_refinement(self):
        f=lambda x:math.exp(-x)
        r=quad.integrate('DQK15I',f,0,1)[0]
        s=sum(quad.integrate('DQK15I',f,i/8,(i+1)/8)[0] for i in range(8))
        self.assertLess(abs(s-1),1e-10)
        self.assertGreater(abs(r-1),1e-6)

    def test_lu(self):
        rng=np.random.default_rng(815)
        for p in ('D','S'):
            for n in (1,2,3,4,7,12):
                A=rng.normal(size=(n,n))+np.eye(n)*2
                if n>1: A[0,0]=0
                b=rng.normal(size=n)
                for tr in (False,True):
                    r=linpack.compute(p+'GESL',np.c_[A,b],tr)
                    np.testing.assert_allclose(r,np.linalg.solve(A.T if tr else A,b),atol=3e-5,rtol=3e-5)

    def test_structured(self):
        for p in ('D','S'):
            for n in range(1,16):
                A=np.eye(n)*4+np.eye(n,k=1)+np.eye(n,k=-1)
                b=np.arange(1,n+1)
                R=linpack.compute(p+'POFA',A)
                np.testing.assert_allclose(R.T@R,A,atol=1e-6)
                for k in ('POSL','PTSL','GTSL'):
                    x=linpack.compute(p+k,np.c_[A,b])
                    np.testing.assert_allclose(A@x,b,atol=3e-6)
                if n>1:
                    A[0,0]=0
                    A[0,1]=2
                    x=linpack.compute(p+'GTSL',np.c_[A,b])
                    np.testing.assert_allclose(A@x,b,atol=5e-6)

    def test_invalid_inputs(self):
        for k,m in [('DGEFA',[[1,2],[2,4]]),('SPOFA',[[1,2],[2,1]]),('DPTSL',[[1,1,2],[1,1,2]]),('SGTSL',[[1,0,1,1],[0,1,0,1],[1,0,1,1]])]:
            with self.assertRaises(ValueError): linpack.compute(k,m)
        with self.assertRaises(ValueError): quad.integrate('QK15I',math.sin,-1,1)
        with self.assertRaises(ValueError): nml.calculate('dpchim',{'knots':[[1,1],[1,2]]})

    def test_hermite(self):
        for T in (np.float32,np.float64):
            x=np.array([-2,-1,0,2,3],dtype=T)
            y=x**3
            d=3*x*x
            q=np.array([1.5,-2.5,.5,3,0,3.5],dtype=T)
            v,dv=hermite.evaluate(x,y,d,q)
            np.testing.assert_allclose(v,q**3)
            np.testing.assert_allclose(dv,3*q*q)
            self.assertAlmostEqual(hermite.endpoint(x,np.diff(y)/np.diff(x)),27)
            for a,b in [(-2,3),(1,-1),(-3,-2.5),(2,4),(.5,.75),(-.5,2.25),(1,1)]:
                self.assertAlmostEqual(hermite.integrate(x,y,d,T(a),T(b)),(b**4-a**4)/4,delta=1e-5)
            self.assertAlmostEqual(hermite.between(x,y,d,4,0),-65/4)

    def test_monotone(self):
        x=np.array([0.,.5,1.,3.,8.])
        y=np.array([0.,2.,2.,4.,5.])
        d,n=hermite.slopes(x,y)
        self.assertEqual(n,0)
        self.assertTrue((np.diff(hermite.evaluate(x,y,d,np.linspace(0,8,1001))[0])>=-1e-12).all())
        self.assertEqual(hermite.slopes(x,np.array([0.,2.,2.,1.,3.]))[1],2)
        np.testing.assert_allclose(hermite.slopes(x,x**2)[0][1],.75)

    def test_series(self):
        import series
        for T in (np.float32,np.float64):
            for x in [-1,-.25,0,.5,1]:
                self.assertAlmostEqual(series.evaluate([2,.5,.125],x,T),1+.5*x+.125*(2*x*x-1))
            self.assertEqual(series.retain([2,.5,.125,.001],.01),3)
            self.assertEqual(series.constants(T)[3],np.nextafter(T(1),T(2))-T(1))
            self.assertEqual(series.constants(T)[2],T(1)-np.nextafter(T(1),T(0)))
