import sys, math as m, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
import nml, special as s, extra_lin as lin

def value(key,**p):
    return nml.calculate(key,p)['summary']['Value']

class SpecialTests(unittest.TestCase):
    def close(self,a,b):
        self.assertTrue(m.isclose(a,b,rel_tol=3e-13,abs_tol=1e-310),(a,b))

    def test_error_functions(self):
        for x in [-4,-2,-1,-1e-12,0,1e-12,1,1.01,2,2.01,9,25]:
            self.close(value('derf',x=x),m.erf(x))
            self.close(value('derfc',x=x),m.erfc(x))

    def test_gamma(self):
        for x in [-20.2,-10.5,-1.5,-.01,.01,.5,1,2,10,10.1,95]:
            self.close(value('dgamma',x=x),m.gamma(x))
            self.close(value('dgamr',x=x),1/m.gamma(x))
            self.close(value('dlngam',x=x),m.lgamma(x))
        self.assertEqual(value('dgamr',x=-2),0)

    def test_beta(self):
        for a,b in [(.2,.8),(2,3),(.1,50),(12,40),(120,140)]:
            ref=m.lgamma(a)+m.lgamma(b)-m.lgamma(a+b)
            self.close(value('dlbeta',a=a,b=b),ref)
            self.close(value('dbeta',a=a,b=b),m.exp(ref))

    def test_counts(self):
        for n in [0,5,30,45,100,170]:
            self.close(value('dfac',x=n),m.factorial(n))
            self.close(value('dbinom',n=n,k=n//2),m.comb(n,n//2))

    def test_elementary(self):
        for x in [-.99,-.5,-1e-10,.375,.5,.8]:
            for name,ref in [('dasinh',m.asinh),('datanh',m.atanh),('dlnrel',m.log1p)]:
                self.close(value(name,x=x),ref(x))
        for x in [1,m.nextafter(1,2),2,1e100]: self.close(value('dacosh',x=x),m.acosh(x))
        for x in [-1e300,-8,0,1e-300,1,3]:
            self.close(value('dcbrt',x=x),m.cbrt(x))
            self.assertEqual(s.unpack(x),m.frexp(x))

    def test_bessel_at_one(self):
        for c,refs in zip('JYIK',[(.7651976865579666,.4400505857449335),(.08825696421567696,-.7812128213002887),(1.2660658777520084,.565159103992485),(.4210244382407083,.6019072301972346)]):
            for n,ref in enumerate(refs):
                self.close(s.bessel(c,n,1),ref)
                if c in 'JI': self.close(s.bessel(c,n,-1),(-1)**n*ref)

    def test_wronskians(self):
        for t in [.1,2,3,4,8,20]:
            for x in [m.nextafter(t,0),t,m.nextafter(t,m.inf)]:
                j,y,i,k=([s.bessel(c,n,x,c in 'IK') for n in range(2)] for c in 'JYIK')
                self.close(j[1]*y[0]-j[0]*y[1],2/(m.pi*x))
                self.close(i[0]*k[1]+i[1]*k[0],1/x)

    def test_large_modified_bessel(self):
        self.close(value("dbesi0",x=710)*m.exp(-710),value("dbsi0e",x=710))

    def test_domains(self):
        for key,x in [('dgamma',0),('dbesy1',-2),('dbesk0',0),('datanh',1),('dlnrel',-1),('dfac',171)]:
            with self.assertRaises(ValueError): value(key,x=x)

class MatrixTests(unittest.TestCase):
    def test_inverse(self):
        rng=np.random.default_rng(212)
        for n in (1,3,9):
            a=rng.normal(size=(n,n))
            for u,g in [(a,True),(np.tril(a),False),(np.triu(a),False)]:
                r,d,e=lin.inverse(u,g)
                np.testing.assert_allclose(r,np.linalg.inv(u),atol=1e-11)
                np.testing.assert_allclose(d*10**e,np.linalg.det(u))

    def test_packed_and_band(self):
        for n in (1,3,12):
            for width in range(n):
                r=np.triu(np.tril(np.ones((n,n)),width))+np.eye(n)*3
                a=r.T@r
                b=np.arange(n,dtype=float)
                for w in [None,width]:
                    np.testing.assert_allclose(lin.compact(a,w,b),np.linalg.solve(a,b),atol=1e-13)
                np.testing.assert_allclose(lin.compact(a).ravel(),r.T[np.tril_indices(n)])
                for j,col in enumerate(lin.compact(a,width).T):
                    np.testing.assert_allclose(col[-min(j+1,width+1):],r[max(0,j-width):j+1,j])

    def test_transpose(self):
        for key in ['strsl','dtrsl']:
            r=nml.calculate(key,dict(aug=[[2,1,4],[0,3,5]],transpose=1))
            np.testing.assert_allclose(np.array(r['rows'])[:,1],[2,1])

    def test_bad_matrices(self):
        for a in [[[1,2],[2,1]],[[1,0],[1,1]]]:
            with self.assertRaises(ValueError): lin.compact(np.array(a,float))
        with self.assertRaises(ValueError): lin.inverse(np.zeros((2,2)),True)
        with self.assertRaises(ValueError): lin.triangular(np.ones((2,2)),np.ones(2))
