import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate

def run(k,A,**kw):return calculate(k,dict(A=A,**kw))
def z(k,A,**kw):
    r=np.asarray(run(k,A,**kw)['rows'])
    return r[:,::2]+1j*r[:,1::2]

class Updates(unittest.TestCase):
    def test_roundtrip(self):
        a=[[3,1],[0,2]]
        v=[[1],[1]]
        r=run('dchud',a,v=v)['rows']
        np.testing.assert_allclose(run('dchdd',r,v=v)['rows'],a,atol=1e-13)
    def test_complex(self):
        r=np.array([[4,1j],[0,2]],complex)
        x=np.array([[1+2j],[1j]])
        b=z('cchud',r.tolist(),v=x.tolist())
        np.testing.assert_allclose(b.conj().T@b,r.conj().T@r+x.conj()@x.T,atol=2e-6)
        np.testing.assert_allclose(z('cchdd',b.tolist(),v=x.tolist()),r,atol=2e-6)
    def test_reject(self):
        with self.assertRaises(ValueError):run('schdd',[[1]],v=[[1]])
    def test_rank(self):
        v=run('dchdc',[[1,2],[2,4]],pivot=1)['summary']
        self.assertEqual(v['Numerical rank'],1)
        self.assertEqual(v['Column order'],'2, 1')
    def test_pivot(self):
        v=run('cchdc',[[2,'1i'],['-1i',4]],pivot=1)
        self.assertLess(v['summary']['Maximum reconstruction error'],1e-6)
    def test_exchange(self):
        a=np.array([[3,2,1],[0,2,3],[0,0,4]])
        for job,p in [(1,[2,0,1]),(2,[1,2,0])]:
            r=np.array(run('dchex',a,first=1,last=3,job=job)['rows'])
            np.testing.assert_allclose(r.T@r,a[:,p].T@a[:,p],atol=1e-12)
    def test_qr(self):
        a=[[1,2],[1j,3],[2,2]]
        np.testing.assert_allclose(z('cqrdc',a,part=0)@z('cqrdc',a,part=1),a,atol=1e-6)
    def test_ls(self):
        a=[[1,2],[1j,3],[2,2]]
        b=[[1],[3],[1j]]
        np.testing.assert_allclose(z('cqrsl',a,v=b,part=0),np.linalg.lstsq(a,b,rcond=None)[0],atol=1e-6)
    def test_dependent(self):
        with self.assertRaises(ValueError):z('cqrsl',[[1,1],[1,1]],v=[[1],[1]],part=0)
    def test_svd(self):
        a=[[1,2,1j],[1j,3,1]]
        s=np.array(run('csvdc',a,part=0)['rows']).ravel()
        np.testing.assert_allclose((z('csvdc',a,part=1)*s)@z('csvdc',a,part=2).conj().T,a,atol=1e-6)
