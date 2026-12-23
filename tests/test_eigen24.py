import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate
from eigen24 import ql

def run(k,a,**p):
    return np.array(calculate(k,dict(A=a,**p))['rows'])

class Eigen24(unittest.TestCase):
    def test_random(self):
        rng=np.random.default_rng(24)
        for n in (1,2,5,17,40):
            d,e=rng.normal(size=n),rng.normal(size=n-1)
            a=np.diag(d)+np.diag(e,1)+np.diag(e,-1)
            w,v=ql(d,e)
            np.testing.assert_allclose(w,np.linalg.eigvalsh(a),atol=1e-12)
            np.testing.assert_allclose(a@v,v*w,atol=1e-12)
            np.testing.assert_allclose(v.T@v,np.eye(n),atol=1e-12)
    def test_repeat(self):
        np.testing.assert_allclose(run('tql1',[[0,2],[1,2],[0,2],[1,2]])[:,0],[1,1,3,3])
    def test_pair(self):
        a=run('rg',[[0,-1],[1,0]],part=0)
        np.testing.assert_allclose(sorted(a[:,1]),[-1,1])
    def test_hermitian(self):
        np.testing.assert_allclose(run('chiev',[[2,'1i'],['-1i',2]],part=0)[:,0],[1,3])
    def test_packed(self):
        a=[[3,1,2],[1,5,0],[2,0,6]]
        np.testing.assert_allclose(run('rsp',[[3],[1],[5],[2],[0],[6]],part=0)[:,0],np.linalg.eigvalsh(a))
    def test_scaled(self):
        a=[[0,2,1],[4,2,0]]
        np.testing.assert_allclose(run('rt',a,part=0)[:,0],[0,4],atol=1e-14)
        np.testing.assert_allclose(run('figi2',a)[:,2],[1,2])
    def test_back(self):
        np.testing.assert_allclose(run('bakvec',[[0,2,1],[4,2,0]],B=[[1],[-1]]),[[1],[-2]])
    def test_invalid(self):
        with self.assertRaises(ValueError):run('rt',[[0,2,1],[-4,2,0]],part=0)
        with self.assertRaises(ValueError):run('rsb',[[2,1],[1,3]],width=0,part=0)
    def test_vector(self):
        z=run('ch',[[2,'1i'],['-1i',2]],part=1)
        v=z[:,::2]+1j*z[:,1::2]
        np.testing.assert_allclose(v.conj().T@v,np.eye(2),atol=1e-14)
    def test_split(self):
        np.testing.assert_allclose(run('figi',[[0,1,0],[0,3,-2],[-8,1,0]])[:,2],[0,0,16])
