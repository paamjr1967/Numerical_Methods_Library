import math as m,unittest,sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
import numpy as np
from nml import calculate,default_params

def run(k,**p):
    return calculate(k,{**default_params(k),**p})

def vals(k,**p):
    return np.array(run(k,**p)['rows'])[:,1]

class Sequences(unittest.TestCase):
    def test_j_half(self):
        for x in (.001,1,5,5.01,20,100):
            self.assertAlmostEqual(vals('dbesj',x=x,start=.5)[0],m.sqrt(2/(m.pi*x))*m.sin(x),places=12)
    def test_y_half(self):
        for x in (.001,2,8,99):
            self.assertAlmostEqual(vals('dbesy',x=x,start=.5)[0],-m.sqrt(2/(m.pi*x))*m.cos(x),places=11)
    def test_scaled_i(self):
        for x in (.01,2,100,500,1000):
            ref=-m.expm1(-2*x)/m.sqrt(2*m.pi*x)
            self.assertAlmostEqual(vals('dbesi',x=x,start=.5,kode=2)[0]/ref,1,places=11)
    def test_scaled_k(self):
        for x in (.001,2,100,500,1000):
            self.assertAlmostEqual(vals('dbesk',x=x,start=.5,kode=2)[0]/m.sqrt(m.pi/(2*x)),1,places=12)
    def test_wronskian(self):
        for x in (.05,2,6,45):
            j,y=[vals(k,start=.37,x=x,count=14) for k in ('dbesj','dbesy')]
            np.testing.assert_allclose(j[1:]*y[:-1]-j[:-1]*y[1:],2/(m.pi*x),rtol=1e-11)
    def test_modified_identity(self):
        for x in (1.,100.,1000.):
            i,k=[vals(name,start=1.25,x=x,count=10,kode=2) for name in ('dbesi','dbesk')]
            np.testing.assert_allclose(i[1:]*k[:-1]+i[:-1]*k[1:],1/x,rtol=1e-10)
    def test_signed(self):
        a=run('dbskes',start=.25,count=-4)
        self.assertEqual([r[0] for r in a['rows']],[.25,-.75,-1.75,-2.75])
        np.testing.assert_allclose([r[1] for r in a['rows'][1:]],vals('dbesk',start=.75,count=3,kode=2))
    def test_bickley_origin(self):
        np.testing.assert_allclose(vals('dbskin',x=0,start=1,count=3),[m.pi/2,1,m.pi/4])
    def test_bickley_derivative(self):
        h=1e-5
        d=(vals('dbskin',x=2+h)-vals('dbskin',x=2-h))/(2*h)
        np.testing.assert_allclose(d[1:],-vals('dbskin')[:-1],rtol=1e-8)
    def test_zero(self):
        for k in ('besj','besi'):
            np.testing.assert_equal(vals(k,x=0),[1,0,0,0,0])
    def test_invalid(self):
        for k,p in [('dbesy',dict(x=0)),('dbskes',dict(start=1)),('besks',dict(count=0)),('bskin',dict(start=.25)),('dbesi',dict(x=1000))]:
            with self.assertRaises(ValueError):run(k,**p)
    def test_plot(self):
        r=run('beskes',count=3)
        self.assertEqual(r['plot']['x'],[0,1,2])
        self.assertEqual([v for _,v in r['rows']],r['plot']['y'])
