import unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def check(d1,d2,x,y,p='d'):
    r=calculate(p+'rotmg',dict(d1=d1,d2=d2,x=x,y=y))
    v=calculate(p+'rotm',dict(pairs=[[x,y]],params=r['rows']))
    return r['summary'],r['rows'][0][0],v['rows'][0]

class Modified(unittest.TestCase):
    def test_modes(self):
        for x,y,mode in [(3,4,1),(4,3,0),(4,0,-2)]:
            s,f,v=check(1,1,x,y)
            self.assertEqual(f,mode)
            self.assertAlmostEqual(v[1],0)
            self.assertAlmostEqual(v[0],s['Updated x'])
            self.assertAlmostEqual(v[0]**2*s['Updated d1'],x*x+y*y)
    def test_single(self):
        self.assertEqual(check(1,1,3,4,'s')[2],[6.25,0])
    def test_negative(self):
        self.assertEqual(check(-1,1,1,2)[2],[0,0])
    def test_rescale(self):
        for w in (1e-100,1e100):
            s,f,v=check(w,w,3,4)
            self.assertEqual(f,-1)
            self.assertAlmostEqual(v[0]**2*s['Updated d1']/w,25)
            self.assertEqual(v[1],0)
    def test_continue(self):
        a=calculate('dqdoti',dict(pairs=[[1e16,1],[1,1]],bias=0))['summary']
        self.assertEqual(a['QC'],'10000000000000001')
        b=calculate('dqdota',dict(pairs=[[-1e16,1]],bias=0,qc=a['QC']))
        self.assertEqual(b['summary']['Value'],1)
    def test_offset(self):
        a=calculate('dqdota',dict(pairs=[[.25,.5]],bias=.5,qc='1/4'))
        self.assertEqual(a['summary']['QC'],'7/8')
    def test_invalid(self):
        for t in ['1/0','1/3','test']:
            with self.assertRaises(ValueError):calculate('dqdota',dict(pairs=[[1,2]],bias=0,qc=t))
    def test_parameters(self):
        with self.assertRaises(ValueError):calculate('drotm',dict(pairs=[[1,2]],params=[[2,1,0,0,1]]))
