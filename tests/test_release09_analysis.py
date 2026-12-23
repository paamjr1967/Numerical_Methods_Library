from pathlib import Path
import math,cmath,sys,unittest,json,threading,urllib.request
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml,airy,stiff,oscillatory
from server import Handler,ThreadingHTTPServer

def run(k,**args):
    return nml.calculate(k,{**nml.default_params(k),**args})

class AiryTests(unittest.TestCase):
    def test_origin(self):
        self.assertAlmostEqual(airy.airy(0),1/(3**(2/3)*math.gamma(2/3)),places=14)
        self.assertAlmostEqual(airy.airy(0,True),1/(3**(1/6)*math.gamma(2/3)),places=14)
        self.assertAlmostEqual(airy.airy(1),.1352924163128814,places=14)
        self.assertAlmostEqual(airy.airy(-2,True),-.4123025879563985,places=14)
    def test_scaled(self):
        for x in [-5,-1,.1,1,2,4,8,20]:
            for bi in [True,False]:
                v=airy.airy(x,bi)*math.exp((1 if not bi else -1)*2/3*max(x,0)**1.5)
                self.assertTrue(math.isclose(v,airy.airy(x,bi,True),rel_tol=1e-12))
        self.assertTrue(math.isfinite(run('dbie',x=1000)['summary']['Value']))
        with self.assertRaises(ValueError):run('d9aimp',x=1)
    def test_wronskian(self):
        for x in [-8,-4,-2,-1,0,1,2,4,6]:
            h=1e-4
            def deriv(b):
                return sum(w*airy.airy(x+i*h,b) for i,w in [(-2,1),(-1,-8),(1,8),(2,-1)])/(12*h)
            self.assertAlmostEqual(airy.airy(x)*deriv(True)-airy.airy(x,True)*deriv(False),1/math.pi,places=9)

class OscillationTests(unittest.TestCase):
    def test_finite(self):
        for w in [0,-3,4,4.001,20,80,81,1000]:
            ref=(cmath.exp(-1+1j*w)-1)/(-1+1j*w)
            for i,v in enumerate([ref.real,ref.imag]):
                self.assertAlmostEqual(run('dqawo',w=w,sine=i)['summary']['Integral'],v,places=11)
                self.assertAlmostEqual(run('dqawoe',a=1,b=0,w=w,sine=i)['summary']['Integral'],-v,places=11)
    def test_tail(self):
        for w in [0,1,-2,10,50]:
            for i,v in enumerate([1/(1+w*w),w/(1+w*w)]):
                r=run('dqawfe',w=w,sine=i)
                self.assertAlmostEqual(r['summary']['Integral'],v,delta=1e-8)
        with self.assertRaises(ValueError):run('dqawf',atol=0)
    def test_series(self):
        a=run('dqcheb',a=-1,b=1)['rows']
        for i,u,v in a:
            self.assertAlmostEqual(u,.5 if i in (0,2) else 0.,places=13)
            if i<=12:self.assertAlmostEqual(u,v,places=13)
    def test_limit(self):
        self.assertEqual(run('dqawo',f='abs(x-.327)',limit=1)['summary']['Status'],'Panel limit reached')
        with self.assertRaises(ValueError):run('dqawo',sine=3)

class StiffTests(unittest.TestCase):
    def test_convergence(self):
        vals=[]
        for tol in [1e-4,1e-6]:
            r=run('stiff_system',rtol=tol,atol=tol/100)
            self.assertTrue(all(row[-1]<=1 for row in r['rows']))
            vals.append(abs(r['summary']['x2']-math.exp(-1)))
            self.assertAlmostEqual(r['summary']['x1'],math.cos(1),delta=tol)
        self.assertLess(vals[1],vals[0]/10)
    def test_decay(self):
        r=run('stiff_system',eqs='-1000*x1',start=[[1]],h=.01)
        self.assertLess(abs(r['summary']['x1']),1e-7)
        self.assertGreater(r['summary']['Rejected'],0)
        with self.assertRaises(ValueError):run('stiff_system',atol=0)
    def test_helpers(self):
        for p in 'ds':
            r=run(p+'dajac')['rows']
            np.testing.assert_allclose(r,[[1010,0],[0,11]],rtol=.001)
            np.testing.assert_allclose(run(p+'daslv')['rows'],[[1],[2]])
            np.testing.assert_allclose(run(p+'dawts')['rows'],[[.0011],[.0001]],rtol=1e-6)
            self.assertAlmostEqual(run(p+'danrm')['summary']['Weighted RMS'],math.sqrt(6.5),places=6)
            np.testing.assert_allclose(run(p+'datrp')['rows'],[[-.125,2],[-.25,4]])
        with self.assertRaises(ValueError):run('ddanrm',data=[[2,0]])

class WebTests(unittest.TestCase):
    def test_complex_request(self):
        srv=ThreadingHTTPServer(('127.0.0.1',0),Handler)
        thread=threading.Thread(target=srv.serve_forever,daemon=True)
        thread.start()
        try:
            payload={'method':'cgesl','params':{'A':[['1+i','0'],['0','1-2j']],'x':[['2'],['5']],'trans':0}}
            req=urllib.request.Request('http://127.0.0.1:'+str(srv.server_port)+'/api/calculate',data=json.dumps(payload).encode(),headers={'Content-Type':'application/json'})
            with urllib.request.urlopen(req,timeout=5) as r:
                np.testing.assert_allclose(json.load(r)['result']['rows'],[[1,-1],[1,2]],atol=1e-6)
        finally:
            srv.shutdown()
            srv.server_close()
            thread.join()
