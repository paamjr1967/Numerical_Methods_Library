import io,json,math,sys,tarfile,tempfile,threading,unittest,urllib.request
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml
from import_catalog import import_archive
from server import Handler,ThreadingHTTPServer
import numpy as np

class Tests(unittest.TestCase):
    def runmethod(self,k):return nml.calculate(k,nml.default_params(k))
    def test_01_all_examples(self):
        for k in nml.METHODS:
            with self.subTest(k=k):json.dumps(self.runmethod(k),allow_nan=False)
    def test_02_calculator(self):self.assertEqual(self.runmethod('calculator')['summary']['Value'],27)
    def test_03_daxpy(self):
        self.assertEqual(self.runmethod('daxpy')['rows'],[[1,4,6],[2,5,9],[3,6,12]])
        self.assertEqual(nml.daxpy(3,2,[1,2,3],-1,[4,5,6],1),[10,9,8])
        self.assertEqual(nml.daxpy(0,2,[],1,[4],1),[4])
    def test_04_dasum(self):
        self.assertEqual(self.runmethod('dasum')['summary']['Sum of magnitudes'],6)
        self.assertEqual(nml.dasum(3,[-1,99,2,99,-3],-2),6);self.assertEqual(nml.dasum(0,[],1),0)
    def test_05_idamax(self):
        self.assertEqual(self.runmethod('idamax')['summary']['One-based index'],2)
        self.assertEqual(nml.idamax(3,[5,0,-5,0,1],-2),2);self.assertEqual(nml.idamax(0,[],1),0)
    def test_06_dswap(self):
        self.assertEqual(self.runmethod('dswap')['rows'],[[4,1],[5,2],[6,3]])
        self.assertEqual(nml.dswap(3,[1,2,3],-1,[4,5,6],1),([6,5,4],[3,2,1]))
    def test_07_dot(self):self.assertEqual(self.runmethod('dot')['summary']['Dot product'],32)
    def test_08_norm(self):self.assertAlmostEqual(self.runmethod('norm')['summary']['Euclidean norm'],math.sqrt(14))
    def test_09_solve(self):
        self.assertTrue(np.allclose([r[1] for r in self.runmethod('solve')['rows']],[1.8,1.6]));self.assertLess(self.runmethod('solve')['summary']['Residual infinity norm'],1e-12)
        with self.assertRaises(np.linalg.LinAlgError):nml.calculate('solve',{'aug':[[1,2,3],[2,4,6]]})
    def test_10_det(self):self.assertAlmostEqual(self.runmethod('det')['summary']['Determinant'],11)
    def test_11_inverse(self):self.assertTrue(np.allclose(self.runmethod('inverse')['rows'],np.array([[3,-1],[-1,4]])/11))
    def test_12_eig(self):self.assertTrue(np.allclose(sorted([r[0] for r in self.runmethod('eig')['rows']]),[(7-math.sqrt(5))/2,(7+math.sqrt(5))/2]))
    def test_13_svd(self):self.assertTrue(np.allclose([r[1] for r in self.runmethod('svd')['rows']],[(7+math.sqrt(5))/2,(7-math.sqrt(5))/2]))
    def test_14_interpolate(self):
        self.assertEqual(self.runmethod('interpolate')['summary']['Interpolated value'],4)
        with self.assertRaises(ValueError):nml.calculate('interpolate',{'xy':[[0,1],[0,2]],'q':0})
    def test_15_fit(self):self.assertTrue(np.allclose([r[1] for r in self.runmethod('fit')['rows']],[2,1]))
    def test_16_root(self):
        r=self.runmethod('root')['summary'];self.assertTrue(r['Converged']);self.assertLess(abs(r['Root']-math.sqrt(2)),1e-10)
        with self.assertRaises(ValueError):nml.bisection(lambda x:x*x+1,-1,1,1e-6,20)
    def test_17_minimum(self):self.assertLess(abs(self.runmethod('minimum')['summary']['Minimum location']-2),2e-8)
    def test_18_derivative(self):
        r=self.runmethod('derivative')['summary'];self.assertLess(abs(r['Central first derivative']-math.cos(.5)),2e-8);self.assertLess(abs(r['Central second derivative']+math.sin(.5)),2e-8)
    def test_19_trapezoid(self):self.assertLess(abs(self.runmethod('trapezoid')['summary']['Integral']-2),2e-6)
    def test_20_simpson(self):
        self.assertLess(abs(self.runmethod('simpson')['summary']['Integral']-2),2e-8)
        with self.assertRaises(ValueError):nml.simpson(math.sin,0,1,3)
    def test_21_rk4(self):self.assertLess(abs(self.runmethod('rk4')['summary']['Final value']-math.exp(-2)),1e-8)
    def test_22_stats(self):self.assertAlmostEqual(self.runmethod('stats')['summary']['Mean'],2/3)
    def test_23_fft(self):
        rows=self.runmethod('fft')['rows'];m=max(rows,key=lambda r:r[3]);self.assertEqual(m[0],1);self.assertAlmostEqual(m[3],4)
    def test_24_plot2(self):
        r=self.runmethod('plot2');self.assertEqual(len(r['rows']),201);self.assertAlmostEqual(r['rows'][100][1],0)
    def test_25_plot3(self):
        p=self.runmethod('plot3')['plot'];self.assertEqual(len(p['z']),25);self.assertAlmostEqual(p['z'][12][12],0)
    def test_26_parser(self):
        f,_=nml.parse_expression('sin(pi/2)+x^2',('x',));self.assertEqual(f(2),5);self.assertIn('<mfrac>',nml.mathml('x/2'));self.assertIn('<msqrt>',nml.mathml('sqrt(x)'))
        for e in ['__import__("os")','x.__class__','[1][0]','(lambda:1)()','1e999','[x for x in (1,2)]']:
            with self.subTest(e=e),self.assertRaises((ValueError,SyntaxError)): nml.parse_expression(e,('x',))
        with self.assertRaises(ValueError):nml.parse_expression('2^1001')[0]()
    def test_27_format(self):
        self.assertEqual(nml.fmt(12345,'engineering',2),'12.34e+3');self.assertEqual(nml.fmt(.000123,'engineering',2),'123.00e-6');self.assertEqual(nml.fmt(1234,'fixed',2),'1234.00');self.assertEqual(nml.fmt(1234,'scientific',2),'1.23e+03')
        self.assertEqual(nml.fmt(999.999,'engineering',2),'1.00e+3');self.assertTrue(nml.fmt(5e-324,'engineering',3).endswith('e-324'))
    def test_28_catalog(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'test.tgz';src=b'*DECK DAXPY\nC***PURPOSE  Test\nC***CATEGORY D1A7\n'
            with tarfile.open(p,'w:gz') as a:
                info=tarfile.TarInfo('daxpy.f');info.size=len(src);a.addfile(info,io.BytesIO(src))
                info=tarfile.TarInfo('other.f');info.size=0;a.addfile(info,io.BytesIO())
            r=import_archive(p)['entries'];self.assertEqual(len(r),2);self.assertTrue(next(v for v in r if v['name']=='DAXPY')['status'].startswith('Adapted'));self.assertEqual(next(v for v in r if v['name']=='OTHER')['status'],'Pending migration')
    def test_29_http(self):
        srv=ThreadingHTTPServer(('127.0.0.1',0),Handler);thread=threading.Thread(target=srv.serve_forever,daemon=True);thread.start();url=f'http://127.0.0.1:{srv.server_port}'
        try:
            with urllib.request.urlopen(url+'/api/menu') as r:self.assertEqual(len(json.load(r)['methods']),851)
            with urllib.request.urlopen(url+'/') as r:self.assertIn(b'Numerical Methods Library',r.read())
            payload=json.dumps({'method':'calculator','params':{'f':'2+2'},'format':'fixed','digits':2}).encode();req=urllib.request.Request(url+'/api/calculate',data=payload,headers={'Content-Type':'application/json'})
            with urllib.request.urlopen(req) as r:self.assertEqual(json.load(r)['display']['summary']['Value'],'4.00')
        finally:srv.shutdown();srv.server_close();thread.join()

if __name__=='__main__':unittest.main()



