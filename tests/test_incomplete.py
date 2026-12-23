import math as m, unittest, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def val(k,a,x):
    return calculate(k,dict(a=a,x=x))['summary']['Value']

def seq(x,n=1,kode=1):
    return [v for _,v in calculate('dexint',dict(x=x,n=n,m=5,kode=kode))['rows']]

class Incomplete(unittest.TestCase):
    def test_half(self):
        for x in (.01,.99,1,4,30):
            self.assertAlmostEqual(val('dgami',.5,x),m.sqrt(m.pi)*m.erf(m.sqrt(x)),places=13)
            self.assertAlmostEqual(val('dgamic',.5,x),m.sqrt(m.pi)*m.erfc(m.sqrt(x)),places=13)
    def test_partition(self):
        for a in (.001,1,2.5,40,170):
            for x in (0,.01,.9,1,a,150,300):
                self.assertAlmostEqual((val('dgami',a,x)+val('dgamic',a,x))/m.gamma(a),1,delta=4e-13)
    def test_tricomi(self):
        self.assertAlmostEqual(val('dgamit',3,0),1/6)
        for x in (.001,.3,1):
            self.assertAlmostEqual(val('d9gmit',1,x),-m.expm1(-x)/x)
        self.assertAlmostEqual(val('d9lgit',3,2),m.log((1-5*m.exp(-2))/8))
    def test_log_tail(self):
        self.assertAlmostEqual(val('d9lgic',2,1000),m.log(1001)-1000)
        self.assertEqual(val('dgamic',2,1000),0)
    def test_negative(self):
        self.assertAlmostEqual(val('d9gmic',-1,1),m.exp(-1)-.21938393439552027)
    def test_recurrence(self):
        for x in (.001,.99,1,2,50,1000):
            r=seq(x,kode=2)
            for j in range(1,5):
                self.assertAlmostEqual(j*r[j]+x*r[j-1],1,places=12)
        self.assertEqual(seq(1000),[0.]*5)
        self.assertGreater(seq(1000,kode=2)[0],.00099)
    def test_zero(self):
        self.assertEqual(seq(0,2),[1,.5,1/3,.25,.2])
        with self.assertRaises(ValueError):seq(0)
    def test_reject(self):
        for k,a,x in [('gami',0,1),('gamic',2,-1),('r9gmic',-.1,.5),('d9lgic',3,1),('d9lgit',1,2)]:
            with self.assertRaises(ValueError):val(k,a,x)
