import unittest, sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from nml import calculate

def run(k,data,**args):
    return calculate(k,dict(data=data,**args))['rows']

class Ordering(unittest.TestCase):
    def test_pairs(self):
        for k in ['isort','dsort','ssort']:
            self.assertEqual(run(k,[[2,5],[1,4]],flag=2),[[1,4,2],[2,5,1]])
    def test_keep(self):
        self.assertEqual(run('dsort',[[1,8],[3,9]],flag=-1),[[3,8,2],[1,9,1]])
    def test_ties(self):
        self.assertEqual(run('ipsort',[[3],[1],[3]],flag=-2),[[1,3],[3,3],[2,1]])
    def test_replay(self):
        for t in 'isd':
            data=[[9],[2],[4]]
            r=run(t+'psort',data,flag=1)
            self.assertEqual([v for _,v in r],[9,2,4])
            self.assertEqual(run(t+'pperm',data,perm=[[i] for i,_ in r]),[[2,2],[3,4],[1,9]])
    def test_text(self):
        self.assertEqual(run('hpsort','Z\nA\nB',flag=2),[[2,'A'],[3,'B'],[1,'Z']])
        self.assertEqual(run('hpperm','B\nA',perm=[[2],[1]]),[[2,'A'],[1,'B']])
    def test_bad(self):
        for p in ([[1],[1]],[[0],[2]],[[1]],[[1.5],[2]]):
            with self.assertRaises(ValueError):run('dpperm',[[1],[2]],perm=p)
    def test_types(self):
        with self.assertRaises(ValueError):run('ipsort',[[1.1]],flag=1)
        with self.assertRaises(ValueError):run('dpsort',[[1]],flag=0)
        self.assertEqual(run('spsort',[[16777217],[16777216]],flag=2)[0][0],1)
