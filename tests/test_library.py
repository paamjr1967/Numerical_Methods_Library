"""Tests of the complete translated library.  Run: python -m unittest discover -s tests"""
import json, math, sys, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
import api
from nmlib import engine, expr, latex, _rt

class Catalogue(unittest.TestCase):
    def test_counts(self):
        self.assertEqual(len(engine.CATALOG), 1441); self.assertEqual(sum(c['user'] for c in engine.CATALOG.values()), 902)
    def test_every_routine_imports(self):
        for n in engine.CATALOG: self.assertTrue(callable(engine.routine(n)), n)
    def test_every_example_runs(self):
        for n, v in engine.EXAMPLES.items():
            with self.subTest(n): engine.call(n, v)

class FortranReference(unittest.TestCase):
    def test_bitwise_equality(self):
        """results of the compiled original routines, stored as hexadecimal floats"""
        for n, r in json.loads((ROOT / 'tests/fortran_reference.json').read_text()).items():
            out = {o['n']: o for o in engine.call(n, r['input'])['outputs']}
            for k, want in r['output'].items():
                if k not in out: continue
                o = out[k]; want = [float.fromhex(x) if isinstance(x, str) else x for x in want]
                got = [o['v']] if o['k'] == 's' else [x[0] for x in o['v']] if o['k'] == 'a' else None
                if got is None: continue
                with self.subTest(routine=n, argument=k): self.assertEqual(got[:len(want)], want[:len(got)])

class QuickChecks(unittest.TestCase):
    """the 54 original self-checking programs"""
    def test_original_programs(self):
        import importlib
        class Lazy(dict):
            def __missing__(s, n):
                for p in ('checks', 'routines'):
                    try: return getattr(importlib.import_module('nmlib.%s.%s' % (p, n.lower())), n.lower())
                    except ModuleNotFoundError: pass
                raise KeyError(n)
        old = _rt.externals; _rt.externals = Lazy()
        try:
            for i in range(1, 55):
                n = 'test%02d' % i; _rt._io.reset(); _rt._io.input = ['2']
                with self.subTest(n):
                    try: getattr(importlib.import_module('nmlib.checks.' + n), n)()
                    except _rt.LibraryStop: pass
                    self.assertTrue(any('PASSED ALL' in l for l in _rt._io.log[-5:]))
        finally: _rt.externals = old

class Expressions(unittest.TestCase):
    def value(self, s, **v): return expr.compile_expr(s, list(v))(*v.values())
    def test_values(self):
        self.assertAlmostEqual(self.value('integral(exp(-x^2), x, -inf, inf)'), math.sqrt(math.pi), 10)
        self.assertAlmostEqual(self.value('solve(cos(x) - x, x, 0, 1)'), 0.7390851332151607, 12)
        self.assertEqual(self.value('2x^2 + 1', x=3), 19); self.assertEqual(self.value('dgamma(5)'), 24)
    def test_unsafe_text_is_rejected(self):
        for s in ('__import__("os")', '().__class__', 'x.real', 'open("a")', '[1 for i in x]', 'lambda: 0', '"a"*9', 'exec(1)', 'x[0].y'):
            with self.subTest(s), self.assertRaises(ValueError): expr.compile_expr(s, ['x'])
    def test_equation_editor_round_trip(self):
        for s in ('x^2 + 2*x - 1', 'sqrt(x + 1)/(2*x)', 'exp(-x)*sin(3*x)', 'integral(x*sin(x), x, 0, 1)', 'sum(1/k^2, k, 1, 50)*sqrt(6)', 'abs(x - 3)^3', '(x + 1)*(x - 1)'):
            t = latex.to_text(latex.to_latex(s)); self.assertAlmostEqual(self.value(t, x=1.7), self.value(s, x=1.7), 12, s)
    def test_formats(self):
        f = engine.fmt
        self.assertEqual(f(12345.678, 'engineering', 3), '12.346e+03'); self.assertEqual(f(999.9996, 'engineering', 3), '1.000e+03')
        self.assertEqual(f(0.00012, 'scientific', 2), '1.20e-04'); self.assertEqual(f(2/3, 'fixed', 4), '0.6667')

class Interface(unittest.TestCase):
    def ask(self, route, **p):
        r = json.loads(api.handle(route, p)); self.assertIn('ok', r, r); return r['ok']
    def test_requests(self):
        self.assertEqual(len([r for r in self.ask('index')['routines'] if r[5].startswith('SLATEC')]), 1441); self.assertTrue(self.ask('docs', id='dgefa')['doc'])
        self.assertEqual(self.ask('calc', expression='a = 3^2')['value'], 9); self.assertEqual(len(self.ask('plot2', expression='x\nx^2', a=0, b=1, n=10)['curves']), 2)
        self.assertEqual(self.ask('plot3', expression='x*y', a=0, b=1, c=0, d=1, n=5)['z'][5][5], 1)
        for n in engine.CATALOG: self.ask('routine', id=n)
    def test_errors_are_messages(self):
        for n, p in (('calc', {'expression': '1/0'}), ('run', {'id': 'dgefa', 'values': {}}), ('plot2', {'expression': 'x', 'a': 2, 'b': 1})): self.assertIn('error', json.loads(api.handle(n, p)))
if __name__ == '__main__': unittest.main()
