"""Tests of the part translated from the GNU Scientific Library.  GNU General Public License, version 3 or later."""
import importlib, json, math, sys, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
import api
from nmlib import engine, expr
if not engine.GSL: raise unittest.SkipTest('the GSL part is not installed')
from nmlib import gslrun
g = gslrun.g

def out(name, **v):
    x = {a['n']: a['ex'] for a in engine.GSL[name]['args']}; x.update(v); r = engine.call(name, x)
    return {o['n']: o['v'] for o in r['outputs']}

class Everything(unittest.TestCase):
    def test_every_module_imports(self):
        R = ROOT / 'src/nmlib/gsl'
        for p in R.rglob('*.py'): importlib.import_module('.'.join(('nmlib.gsl',) + p.relative_to(R).with_suffix('').parts))
    def test_every_form_runs_with_its_example(self):
        for k, c in engine.GSL.items():
            with self.subTest(k):
                r = json.loads(api.handle('run', {'id': k, 'values': {a['n']: a['ex'] for a in c['args']}})); self.assertIn('ok', r, r); self.assertTrue(r['ok']['outputs'])
    def test_every_form_has_documentation(self):
        for k in engine.GSL:
            with self.subTest(k): self.assertIn('ok', json.loads(api.handle('docs', {'id': k}))); self.assertIn('ok', json.loads(api.handle('routine', {'id': k})))

class Reference(unittest.TestCase):
    def test_compiled_library(self):
        """values of the original library compiled with gcc, stored as hexadecimal floats"""
        for k, rows in json.loads((ROOT / 'tests/gsl_reference.json').read_text()).items():
            fn = engine.GSL[k]['fn']; f = getattr(g, fn)
            for a, want, status in rows:
                with self.subTest(function=k, arguments=a):
                    if fn != k: q = g.struct('gsl_sf_result_struct'); s = f(*a, q); got = [q.val]
                    else: v = f(*a); s = 0; got = v if isinstance(v, list) else [float(v)]
                    self.assertEqual(s, status)
                    if status == 1: continue
                    for x, y in zip(got, map(float.fromhex, want)):
                        if math.isfinite(y): self.assertTrue(math.isclose(x, y, rel_tol=1e-11, abs_tol=1e-290), (x, y))
                        else: self.assertEqual(repr(x).strip('-'), repr(y).strip('-'))

class Methods(unittest.TestCase):
    """problems with a known solution"""
    def near(self, a, b, d=10): self.assertAlmostEqual(a, b, d)
    def test_quadrature(self): self.near(out('gsl_integration_qags')['integral'], -4)
    def test_linear_system(self):
        x = out('gsl_linalg_LU_solve', A=[[4, 1], [2, 3]], b=[[1], [2]])['x']; self.near(x[0][0], 0.1); self.near(x[1][0], 0.6)
    def test_minimum(self): self.near(out('gsl_min_fminimizer')['minimum at x'], math.pi, 6)
    def test_fit(self):
        r = out('gsl_fit_linear', x=[[0], [1], [2], [3]], y=[[1], [3], [5], [7]], w=''); self.near(r['c0'], 1); self.near(r['c1'], 2)
    def test_capitals_are_distinguished(self):
        f = lambda s: expr.compile_expr(s, [])()
        self.near(f('gsl_sf_bessel_J0(2)'), f('dbesj0(2)')); self.near(f('gsl_sf_bessel_j0(2)'), math.sin(2)/2)
    def test_errors_are_messages(self):
        r = json.loads(api.handle('run', {'id': 'gsl_linalg_LU_solve', 'values': {'A': [[1, 2]], 'b': [[1]]}})); self.assertIn('error', r)
if __name__ == '__main__': unittest.main()
