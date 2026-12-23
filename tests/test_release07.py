"""Numerical regression and API tests for version 0.7."""
import sys,math,json,threading,unittest,urllib.request
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml,singular,sparse,integral_fn as fn
from server import Handler,ThreadingHTTPServer

def run(k,**p):
    return nml.calculate(k,{**nml.default_params(k),**p})

def vec(k,**p):
    return np.array(run(k,**p)['rows'])[:,1]

class SVD(unittest.TestCase):
    def test_shapes(self):
        rng=np.random.default_rng(29)
        for t,tol in [(np.float32,2e-5),(np.float64,1e-12)]:
            for m in range(1,15):
                for n in range(1,15):
                    a=rng.normal(size=(m,n)).astype(t)
                    for j in range(3):
                        if j==1: a[:,0]=a[:,-1]
                        if j==2: a[:,0]=0
                        u,d,v=singular.svdc(a)
                        self.assertLess(abs((u*d)@v.T-a).max(),tol)
                        self.assertLess(abs(d-np.linalg.svd(a,compute_uv=False)).max(),tol)
                        self.assertLess(abs(u.T@u-np.eye(len(d))).max(),tol)
                        self.assertLess(abs(v.T@v-np.eye(len(d))).max(),tol)

    def test_rank(self):
        for k in ['ssvdc','dsvdc']:
            self.assertEqual(run(k,A=[[1,2],[2,4]])['summary']['Numerical rank'],1)
            self.assertEqual(run(k,A=[[0,0]])['summary']['Numerical rank'],0)
            self.assertEqual(run(k,A=np.eye(4))['summary']['Numerical rank'],4)

class Special(unittest.TestCase):
    def test_exp(self):
        for x,y in [(-32,-2550043566357.7866),(-8,-440.3798995348383),(-4,-19.63087447005622),(-1,-1.8951178163559368),(1,.21938393439552027),(4,.0037793524098489067),(10,4.156968929685325e-6)]:
            self.assertTrue(math.isclose(fn.e1(x),y,rel_tol=1e-12),(x,fn.e1(x),y))
            self.assertAlmostEqual(run('dei',x=-x)['summary']['Value'],-fn.e1(x))
        with self.assertRaises(ValueError): fn.e1(0)

    def test_dilog(self):
        c=math.pi**2/6
        for x,y in [(-1,-c/2),(0,0),(.5,c/2-math.log(2)**2/2),(1,c),(2,1.5*c)]:
            self.assertAlmostEqual(fn.spence(x),y,places=13)
        for x in [3,10,100]:
            self.assertAlmostEqual(fn.spence(x)+fn.spence(1/x),2*c-.5*math.log(x)**2,places=13)

    def test_gamma(self):
        for x in [.001,.5,1.,2.2,9.99,10.,100.,111.5]:
            self.assertAlmostEqual(fn.gamma_series(x,False),math.lgamma(x),places=11)
            self.assertTrue(math.isclose(fn.gamma_series(x,True),math.gamma(x)/math.gamma(x+.5),rel_tol=1e-13))
        with self.assertRaises(ValueError):run('dgamrn',x=0)

class SparseTests(unittest.TestCase):
    def test_products(self):
        e=[[1,2,1],[2,1,2],[1,2,2],[1,1,4],[2,2,5]]
        for p in 'sd':
            np.testing.assert_allclose(vec(p+'smv',entries=e,n=2,rhs=[[1],[2]]),[10,12])
            np.testing.assert_allclose(vec(p+'smtv',entries=e,n=2,rhs=[[1],[2]]),[8,13])
            np.testing.assert_allclose(vec(p+'sdi'),[8,12,14])
            np.testing.assert_allclose(vec(p+'sds'),[.25,.25,1/3])
            np.testing.assert_allclose(vec(p+'sd2s'),[1/17,1/18,1/10])

    def test_storage(self):
        self.assertEqual([r[1] for r in run('ds2y')['rows'][:4]],[1,3,6,8])
        self.assertEqual(run('ds2lt')['summary']['Nonzeros'],5)
        for i,j,w,b,d in run('dsdscl')['rows']:
            if i==j:self.assertAlmostEqual(w,1)
            self.assertAlmostEqual(b,d*[2,4,7][i-1])

    def test_solvers(self):
        for p in 'sd':
            for name in ('cg','cgn','sdcg','sdcgn'):
                k=p+name
                np.testing.assert_allclose(vec(k),[1,2,3],atol=2e-5)
                self.assertEqual(run(k)['summary']['Status'],'Tolerance met')
                self.assertEqual(run(k,limit=1)['summary']['Status'],'Iteration limit')
                self.assertEqual(run(k,rhs=[[0],[0],[0]])['summary']['Iterations'],0)
            np.testing.assert_allclose(vec(p+'sdcgn',n=2,entries=[[1,1,2],[1,2,1],[2,2,3]],rhs=[[4],[6]]),[1,2],atol=2e-5)

    def test_reject(self):
        for k,e in [('dsmv',[[0,1,1]]),('dsmv',[[1.5,1,1]]),('dsds',[[1,1,1]]),('dcg',[[1,2,1]])]:
            with self.assertRaises(ValueError): run(k,entries=e)

class NonlinearTests(unittest.TestCase):
    def test_jacobians(self):
        np.testing.assert_allclose(run('dfdjc1')['rows'],[[3,1],[1,-1]],atol=1e-7)
        np.testing.assert_allclose(run('dfdjc3')['rows'],[[1,1],[1,-1],[2,1]],atol=1e-7)
        np.testing.assert_allclose(vec('dckder'),[1,1])
        self.assertLess(vec('dckder',A=[[0,0],[0,0]]).max(),.1)
        self.assertLessEqual(run('ddoglg',param=.1)['summary']['Step length'],.10000001)

    def test_solve(self):
        for key in ['dnsq','dnsqe','snsq','snsqe']:
            np.testing.assert_allclose(vec(key),[2,1],atol=2e-5)
        for k in ['dnls1','dnls1e','snls1','snls1e']:
            np.testing.assert_allclose(vec(k),[72/35,36/35],atol=2e-5)
        np.testing.assert_allclose(vec('dnsq',start=[[0],[0],[0]],eqs='x1-1\nx2-2\nx3-3'),[1,2,3],atol=1e-7)
        for k in ['dnsq','dnls1']:
            np.testing.assert_allclose(vec(k,eqs='10*(y-x^2)\n1-x',start=[[-1.2],[1]]),[1,1],atol=1e-7)

    def test_curve(self):
        out=run('curve_fit')
        self.assertAlmostEqual(out['summary']['x1'],2,places=7)
        self.assertAlmostEqual(out['summary']['x2'],math.log(2),places=7)
        self.assertLess(out['summary']['RMSE'],1e-7)
        self.assertIn('x1',nml.mathml('x1*exp(x2*x)'))
        with self.assertRaises(ValueError): run('curve_fit',xy=[[1,2]])

    def test_stopping(self):
        self.assertEqual(run('dnsq',limit=1)['summary']['Status'],'Iteration limit')
        self.assertEqual(run('dnsq',eqs='1\n1')['summary']['Status'],'Stalled above tolerance')
        for eqs in ['x','x\nz','x\nx.real','x=1\ny=2']:
            with self.assertRaises((SyntaxError,ValueError)): run('dnsq',eqs=eqs)

    def test_web(self):
        server=ThreadingHTTPServer(('127.0.0.1',0),Handler)
        thread=threading.Thread(target=server.serve_forever,daemon=True)
        thread.start()
        def post(path,data):
            req=urllib.request.Request('http://127.0.0.1:'+str(server.server_port)+'/api/'+path,data=json.dumps(data).encode(),headers={'Content-Type':'application/json'})
            with urllib.request.urlopen(req,timeout=5) as r:return json.load(r)
        try:
            p=nml.default_params('dnsq')
            p['eqs']='x1^2+x2^2-5\nx1-x2-1'
            self.assertEqual(post('equation',dict(expression=p['eqs'],multiple=True))['mathml'].count('<math '),2)
            np.testing.assert_allclose(np.array(post('calculate',dict(method='dnsq',params=p))['result']['rows'])[:,1],[2,1])
        finally:
            server.shutdown()
            server.server_close()
            thread.join()

class Compact(unittest.TestCase):
    def test_blas(self):
        a=np.array([[4.,1],[1,3]])
        x=np.array([2.,3])
        y=np.ones(2)
        u=np.triu(a)
        for p in 'sd':
            for key in ['gbmv','sbmv','spmv']:
                np.testing.assert_allclose(vec(p+key,alpha=2,beta=3),2*a@x+3*y)
            for key in ['tb','tp']:
                for flag in (0,1):
                    c=u.T if flag else u
                    np.testing.assert_allclose(vec(p+key+'mv',trans=flag),c@x)
                    np.testing.assert_allclose(vec(p+key+'sv',trans=flag),np.linalg.solve(c,x),atol=1e-6)
            for key,w in [('spr',np.outer(x,x)),('spr2',np.outer(x,y)+np.outer(y,x))]:
                np.testing.assert_allclose(vec(p+key),(a+w).T[np.tril_indices(2)])

    def test_rectangle(self):
        a=np.array([[1,2,0],[3,4,5.]])
        np.testing.assert_allclose(vec('dgbmv',A=a,trans=1,vy=[[0],[0],[0]]),a.T@[2,3])
        with self.assertRaises(ValueError):run('dtbsv',width=0)
        with self.assertRaises(ValueError):run('dtpsv',A=[[1,0],[0,0]])
