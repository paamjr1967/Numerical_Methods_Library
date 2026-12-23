import sys, unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import level1 as lib
import numpy as np

class Level1(unittest.TestCase):
    def test_inventory(self):
        rows=lib.inventory()['entries']
        names={r['name'] for r in rows}
        self.assertEqual(len(names),1441)
        self.assertEqual(sum(r['purpose'].startswith('user') for r in rows),902)
        self.assertEqual(sum(r['status'].startswith('Adapted') for r in rows),828)
        for r in rows:
            deps=r['purpose'].split(': ')[1]
            if deps!='none':
                self.assertFalse(set(deps.split())-names)

    def test_vectors(self):
        for name,op in lib.OPS.items():
            if op=='givens': continue
            with self.subTest(name=name):
                x=np.array([1+2j,8,-3+1j]) if name in lib.COMPLEX else np.array([1,8,-3])
                y=np.array([2-1j,5+1j]) if name in lib.COMPLEX else np.array([2,5])
                u=x[::-2]
                out=lib.run(name,2,x,-2,y,1,a=2,c=0,s=1)
                mags=abs(u.real)+abs(u.imag)
                if op=='scale': expected=[2*x[0],8,2*x[2]]
                if op=='copy': expected=u
                if op=='swap': expected=([y[1],8,y[0]],u)
                if op=='rotate': expected=([y[1],8,y[0]],-u)
                if op=='axpy': expected=2*u+y
                if op=='asum': expected=mags.sum()
                if op=='imax': expected=mags.argmax()+1
                if op=='dot': expected=np.vdot(u,y) if name=='CDOTC' else np.dot(u,y)
                if isinstance(out,tuple):
                    for a,b in zip(out,expected): np.testing.assert_allclose(a,b)
                else: np.testing.assert_allclose(out,expected)

    def test_rotation(self):
        for name in ('SROTG','DROTG'):
            for a,b in [(0,0),(3,4),(-4,3),(0,-1),(2,-2),(1,0)]:
                r,z,c,s=lib.run(name,a=a,b=b)
                np.testing.assert_allclose([c*a+s*b,c*b-s*a,c*c+s*s],[r,0,1],atol=1e-6)
                self.assertAlmostEqual(z,s if abs(a)>abs(b) else 1/c if c and b else 1 if b else 0,places=5)

    def test_mixed_precision(self):
        x=[2**24,1,-2**24]
        self.assertEqual(lib.run('DSDOT',3,x,y=[1]*3),1)
        self.assertEqual(lib.run('SDOT',3,x,y=[1]*3),0)

    def test_complex(self):
        self.assertEqual(lib.run('ICAMAX',2,[3+3j,5]),1)
        self.assertEqual(lib.run('CDOTC',1,[1j],y=[1j]),1)
        self.assertEqual(lib.run('CDOTU',1,[1j],y=[1j]),-1)
        self.assertEqual(lib.run('CAXPY',1,[1j],y=[1],a=1j)[0],0)


