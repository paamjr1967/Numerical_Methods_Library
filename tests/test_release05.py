import unittest, math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml, splines

def run(k,**params):
    return nml.calculate(k,{**nml.default_params(k),**params})

class BlasTests(unittest.TestCase):
    def test_all_real_operations(self):
        a=np.array([[2.,1.],[1.,3.]])
        u=np.triu(a)
        b=np.array([[1.,2.],[3.,4.]])
        x=np.array([[1.],[2.]])
        y=np.array([[3.],[4.]])
        c=np.eye(2)
        expected=dict(gemv=a@x,symv=a@x,trmv=u@x,trsv=np.linalg.solve(u,x),
            ger=a+x@y.T,syr=a+x@x.T,syr2=a+x@y.T+y@x.T,gemm=a@b,symm=a@b,
            syrk=a@a.T,syr2k=a@b.T+b@a.T,trmm=u@b,trsm=np.linalg.solve(u,b))
        for prefix in 'sd':
            for k,v in expected.items():
                with self.subTest(method=prefix+k):
                    np.testing.assert_allclose(run(prefix+k)['rows'],v,rtol=2e-6)

    def test_rectangular(self):
        a=np.arange(6.).reshape(3,2)
        b=np.arange(12.).reshape(4,3)
        c=np.ones((2,4))
        r=run('dgemm',A=a,B=b,C=c,trans=1,tb=1,alpha=-.7,beta=.25)
        np.testing.assert_allclose(r['rows'],-.7*a.T@b.T+.25*c)
        r=run('dsyr2k',A=a,B=a+1,trans=1)
        np.testing.assert_allclose(r['rows'],a.T@(a+1)+(a+1).T@a)

    def test_right(self):
        a=np.array([[3.,2.],[0,4.]])
        b=np.arange(6.).reshape(3,2)
        for trans in (0,1):
            u=a.T if trans else a
            r=run('dtrsm',A=a,B=b,trans=trans,right=1,alpha=2)
            np.testing.assert_allclose(r['rows']@u,2*b,atol=1e-13)
            np.testing.assert_allclose(run('dtrmm',A=a,B=b,trans=trans,right=1)['rows'],b@u)

    def test_invalid(self):
        for k,args in [('dgemm',dict(C=[[1]])),('dsymm',dict(A=[[1,2],[0,1]])),
                       ('dtrsv',dict(A=[[0,1],[0,1]])),('sger',dict(x=[[1]]))]:
            with self.assertRaises(ValueError): run(k,**args)

class QuadTests(unittest.TestCase):
    def test_all_keys(self):
        for key,order in enumerate((15,21,31,41,51,61),1):
            r=run('dqage',key=key,f='exp(x)',a=1,b=0)['summary']
            self.assertAlmostEqual(r['Integral'],1-math.e,places=13)
            self.assertEqual(r['Evaluations'],order)

    def test_panels(self):
        out=run('dqage')
        r=out['summary']
        self.assertGreater(r['Panels'],1)
        self.assertEqual(r['Evaluations'],21*(2*r['Panels']-1))
        self.assertAlmostEqual(r['Integral'],2/3,places=10)
        self.assertAlmostEqual(sum(row[2] for row in out['rows']),r['Integral'])
        self.assertEqual(run('dqag',limit=1)['summary']['Status'],'Panel limit reached')

    def test_weights(self):
        self.assertAlmostEqual(run('dqwgtc')['summary']['Weight'],-4)
        self.assertAlmostEqual(run('dqwgtf',mode=2)['summary']['Weight'],math.sin(.5))
        for i in range(4):
            v=math.sqrt(.25*.75)
            if i&1: v*=math.log(.25)
            if i&2: v*=math.log(.75)
            self.assertAlmostEqual(run('dqwgts',mode=i+1)['summary']['Weight'],v)

    def test_domains(self):
        with self.assertRaises(ValueError):run('dqag',atol=0,rtol=0)
        with self.assertRaises(ValueError):run('dqwgtc',x=.5)

class OdeTests(unittest.TestCase):
    def test_single_step(self):
        for name in ('dfehl','defehl'):
            self.assertAlmostEqual(run(name,f='t^2',y0=0,h=-.5)['summary']['Value'],-.125/3,places=7)
    def test_time_directions(self):
        for k in ['dderkf','drkfs','derkf','derkfs']:
            for end in [2,-1]:
                r=run(k,end=end,h=2)
                self.assertEqual(r['rows'][-1][0],end)
                self.assertAlmostEqual(r['summary']['Final value'],math.exp(-end),delta=5e-5 if k in ('derkf','derkfs') else 1e-8)
                self.assertGreater(r['summary']['Rejected'],0)
    def test_nonlinear(self):
        r=run('dderkf',f='y*(1-y)',y0=.5,end=3)
        self.assertAlmostEqual(r['summary']['Final value'],1/(1+math.exp(-3)),places=8)
    def test_invalid(self):
        for p in [dict(h=0),dict(end=0),dict(atol=-1)]:
            with self.assertRaises(ValueError):run('dderkf',**p)

class SplineTests(unittest.TestCase):
    def test_cubic(self):
        x=np.array([-1.,0,.25,1.5,3.])
        for mode,left,right in [(1,3,27),(2,-6,18)]:
            r=run('dpchsp',knots=np.column_stack([x,x**3]),mode=mode,left=left,right=right)
            np.testing.assert_allclose(np.array(r['rows'])[:,2],3*x*x,atol=1e-12)
    def test_natural(self):
        d=run('pchsp',knots=[[0,1],[2,5]])['rows']
        self.assertEqual([v[2] for v in d],[2,2])
    def test_sign(self):
        for u,v,s,expected in [(0,0,0,0),(1,1,1,1),(0,-1,-1,-1),(1,-1,1,2),(3,3,1,3)]:
            self.assertEqual(splines.check(u,v,s,np.float64),expected)
        self.assertEqual(run('dpchcm',knots=[[0,0,0],[1,1,0],[2,0,0]])['summary']['Overall code'],2)
    def test_slopes(self):
        r=run('dpchci',knots=[[0,0],[1,2],[2,4]])['rows']
        self.assertEqual([v[2] for v in r],[0,2,0])
        with self.assertRaises(ValueError):run('dpchsp',knots=[[1,1],[1,2]])
