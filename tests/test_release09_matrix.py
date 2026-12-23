import unittest,sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import nml,complex_matrix as cm,krylov,sparse

def run(k,**args):
    return nml.calculate(k,{**nml.default_params(k),**args})

def matrix(k,**args):
    z=np.array(run(k,**args)['rows'])
    return z[:,::2]+1j*z[:,1::2]

class ComplexTests(unittest.TestCase):
    def test_literals(self):
        np.testing.assert_allclose(cm.read([['2-3i','i'],['-2j',' 1 + 4i ']]),[[2-3j,1j],[-2j,1+4j]])
        for s in ['i+j','inf','nan','1+2*3i','']:
            with self.assertRaises(ValueError):cm.read([[s]])

    def test_random_lu(self):
        rng=np.random.default_rng(67)
        for n in [1,3,12,32]:
            a=(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))).astype(np.complex64)
            b=(rng.normal(size=(n,1))+1j*rng.normal(size=(n,1))).astype(np.complex64)
            for trans in (0,1):
                v,_,_=cm.dense('CGESL',a,b,trans)
                np.testing.assert_allclose(v,np.linalg.solve(a.conj().T if trans else a,b),atol=2e-5)
            inv,d,_=cm.dense('CGEDI',a)
            np.testing.assert_allclose(inv@a,np.eye(n),atol=2e-5)
            det=complex(d['Det real'],d['Det imaginary'])*10**d['Power of ten']
            np.testing.assert_allclose(det,np.linalg.det(a.astype(complex)),rtol=1e-5)

    def test_positive(self):
        a=np.array([[4,1+1j],[1-1j,3]])
        b=np.array([[1+1j],[2]])
        for k in ['cpofs','cpoir','cposl','cppsl','cgefs','cgeir']:
            np.testing.assert_allclose(matrix(k),np.linalg.solve(a,b),atol=2e-6)
        r=matrix('cpofa')
        np.testing.assert_allclose(r.conj().T@r,a,atol=2e-6)
        np.testing.assert_allclose(matrix('cppfa').ravel(),r.T[np.tril_indices(2)])
        np.testing.assert_allclose(matrix('cpodi'),np.linalg.inv(a),atol=2e-6)
        np.testing.assert_allclose(matrix('cppdi').ravel(),np.linalg.inv(a).T[np.tril_indices(2)],atol=2e-6)

    def test_triangular(self):
        a=np.array([[4,1+1j],[0,3]])
        b=np.array([[1+1j],[2]])
        for trans in (0,1):
            z=a.conj().T if trans else a
            np.testing.assert_allclose(matrix('ctrsl',trans=trans),np.linalg.solve(z,b),atol=2e-6)
            np.testing.assert_allclose(matrix('ctrsv',trans=trans),np.linalg.solve(z,b),atol=2e-6)
            np.testing.assert_allclose(matrix('ctrmv',trans=trans),z@b,atol=2e-6)
            right=np.array([[1,2-1j],[1+1j,2]])
            np.testing.assert_allclose(matrix('ctrmm',trans=trans),z@right,atol=2e-6)
            np.testing.assert_allclose(matrix('ctrsm',trans=trans),np.linalg.solve(z,right),atol=2e-6)
        np.testing.assert_allclose(matrix('ctrdi'),np.linalg.inv(a),atol=2e-6)

    def test_blas(self):
        a=np.array([[4,1+1j],[1-1j,3]])
        b=np.array([[1,2-1j],[1+1j,2]])
        x=np.array([[1+1j],[2]])
        y=np.array([[1],[2-1j]])
        for k in ['cgemm','chemm']:np.testing.assert_allclose(matrix(k,alpha=2,beta=3),2*a@b+3*np.eye(2))
        for k in ['cgemv','chemv']:np.testing.assert_allclose(matrix(k),a@x)
        np.testing.assert_allclose(matrix('cgeru'),a+x@y.T)
        np.testing.assert_allclose(matrix('cgerc'),a+x@y.conj().T)
        np.testing.assert_allclose(matrix('cher'),a+x@x.conj().T)
        np.testing.assert_allclose(matrix('cher2'),a+x@y.conj().T+y@x.conj().T)
        for k in ['cher','csyr']:
            tr=lambda z:z.conj().T if k=='cher' else z.T
            np.testing.assert_allclose(matrix(k+'k'),a@tr(a))
            np.testing.assert_allclose(matrix(k+'2k'),a@tr(b)+b@tr(a))

    def test_invalid(self):
        for k,a in [('cpofa',[[1,2],[2,1]]),('cpofa',[[2,'i'],['i',2]]),('cgefa',[[1,1],[1,1]]),('ctrdi',[[0,1],[0,2]])]:
            with self.assertRaises(ValueError):run(k,A=a)

class SparseTests(unittest.TestCase):
    def test_sparse(self):
        for name in krylov.NAMES:
            r=run(name.lower())
            self.assertIn(r['summary']['Status'],('Tolerance met','Direct solve'),name)
            np.testing.assert_allclose(np.array(r['rows'])[:,1],[1,2,3],atol=3e-5)

    def test_rhs_immutable(self):
        a=sparse.columns(np.array([[1,1,3],[2,2,5],[1,2,1],[2,1,-1]]),2,np.float64)
        for k in ['CGS','BCG','SDCGS','SDBCG','GMRES','SDGMR','OMN','SDOMN']:
            b=np.array([5.,9.])
            x,h,status=krylov.solve(k,a,b,1e-9,50)
            np.testing.assert_array_equal(b,[5,9])
            np.testing.assert_allclose(x,[1,2],atol=1e-8)
            self.assertLessEqual(h[-1],1e-9)

    def test_breakdown(self):
        self.assertEqual(run('dgmres',limit=1)['summary']['Status'],'Iteration limit')
        self.assertEqual(run('dsjac',rhs=[[0],[0],[0]])['summary']['Iterations'],0)
        with self.assertRaises(ValueError):run('dsdcgs',entries=[[1,2,1]])
        with self.assertRaises(ValueError):run('dsli',entries=[[1,1,1],[2,2,1],[3,3,1],[1,3,2]])
