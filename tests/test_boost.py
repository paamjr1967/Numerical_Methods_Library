"""Tests of the part translated from Boost.Math.  MIT License."""
import importlib, json, math, re, sys, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
import api
from nmlib import boostrun, engine, expr, latex
REF = json.loads((ROOT / 'tests/boost_reference.json').read_text())
def out(name, **v):
    x = {a['n']: a['ex'] for a in engine.BOOST[name]['args']}; x.update(v); return {o['n']: o['v'] for o in engine.call(name, x)['outputs']}
def dec(v): return [dec(x) for x in v] if isinstance(v, list) else float.fromhex(v) if isinstance(v, str) else v
def flat(v, o):
    if isinstance(v, complex): o += [v.real, v.imag]
    elif isinstance(v, (list, tuple)):
        o.append(float(len(v)))
        for x in v: flat(x, o)
    else: o.append(float(v))
    return o

class Everything(unittest.TestCase):
    def test_every_module_imports(self):
        R = ROOT / 'src/nmlib/boost'
        for p in R.rglob('*.py'): importlib.import_module('.'.join(('nmlib.boost',) + p.relative_to(R).with_suffix('').parts))
    def test_counts(self): self.assertEqual(len(engine.BOOST), 645); self.assertEqual(sum('nat' in c for c in engine.BOOST.values()), 543)
    def test_every_form(self):
        for k, c in engine.BOOST.items():
            with self.subTest(k):
                r = json.loads(api.handle('run', {'id': k, 'values': {a['n']: a['ex'] for a in c['args']}})); self.assertIn('ok', r, r); self.assertTrue(r['ok']['outputs'])
                for q in ('routine', 'docs'): self.assertIn('ok', json.loads(api.handle(q, {'id': k})))
                for x in c['cat']: self.assertIn(x, engine.CLASSES)
    def test_every_choice_runs(self):
        for k, c in engine.BOOST.items():
            for a in c['args']:
                for v in a.get('choices', []):
                    with self.subTest(form=k, choice=v): self.assertTrue(out(k, **{a['n']: v}))

class Reference(unittest.TestCase):
    """values of the original library compiled with g++, stored as hexadecimal floats"""
    def same(self, got, want, tol):
        self.assertEqual(len(got), len(want))
        for x, y in zip(got, want):
            if y != y: self.assertNotEqual(x, x)
            elif math.isfinite(y): self.assertTrue(math.isclose(x, y, rel_tol=tol, abs_tol=tol*1e-2), (x, y))
            else: self.assertEqual(x, y)
    def test_functions_of_numbers(self):
        for k, rows in REF['scalar'].items():
            f = boostrun.function(k); t = [a['t'] for a in engine.BOOST[k]['args']]
            for a, want in rows:
                a = [complex(*x) if c == 'C' else int(x) if c == 'I' else x for x, c in zip(dec(a), t)]
                with self.subTest(function=k, arguments=a):
                    if want is None: self.assertRaises(ArithmeticError, f, *a); continue
                    v = f(*a); self.same([v.real, v.imag] if isinstance(v, complex) else [float(v)], dec(want), 1e-11)
    def test_forms(self):
        for k, rows in REF['forms'].items():
            c = engine.BOOST[k]; f = boostrun.function(k)
            for a, want in rows:
                b = []
                for x, q in zip(dec(a), c['args']):
                    if q['k'] == 'f': b.append(boostrun.compile_user(q['ex'], q['sig']) if q['ex'] else None)
                    elif q['t'] == 'C': b.append([complex(*z) for z in x] if q['k'] == 'a' else complex(*x))
                    elif q['k'] == 's' and (q['t'] == 'I' or 'choices' in q): b.append(int(x))
                    else: b.append(x)
                with self.subTest(form=k, arguments=a):
                    if want is None: self.assertRaises(ArithmeticError, f, *b); continue
                    r = f(*b); g = []
                    for v in r if c.get('tuple') else [r]: flat(v, g)
                    if k == 'boost_minimum_gradient': self.same(g[:1], dec(want)[:1], 1e-6); continue      # iterative: rounding of the system library may change the path
                    if k == 'boost_minimum_global': self.assertLess(g[0], 1.1*dec(want)[0] + 1e-6); continue
                    self.same(g, dec(want), REF['tolerance'].get(k, 1e-10))

class Use(unittest.TestCase):
    def test_calculator(self):
        self.assertAlmostEqual(expr.compile_expr('boost_lambert_w0(1)')(), 0.5671432904097838)
        self.assertAlmostEqual(expr.compile_expr('integral(boost_normal_pdf(x, 0, 1), x, -1, 1)')(), 0.6826894921370859)
    def test_infinite_limits(self): self.assertAlmostEqual(out('boost_quad_tanh_sinh', f='1/(1 + x^2)', a='-inf', b='inf')['integral'], math.pi)
    def test_overflow_inside_a_user_function(self): self.assertAlmostEqual(out('boost_quad_sinh_sinh', f='exp(-x^4)')['integral'], 2*math.gamma(1.25), 10)
    def test_system_with_two_variables(self):
        r = out('boost_hamiltonian', dHdp='v[1] = p[1]\nv[2] = p[2]', dHdq='g[1] = q[1]\ng[2] = 4*q[2]', p0='0\n0', q0='1\n1', steps='100')['solution']; t, p1, p2, q1, q2 = r[-1]
        self.assertAlmostEqual(q1, math.cos(t), 6); self.assertAlmostEqual(q2, math.cos(2*t), 5)
    def test_minimum_in_five_variables(self):
        for m in engine.BOOST['boost_minimum_global']['args'][4]['choices'][:3]:
            with self.subTest(m): self.assertLess(out('boost_minimum_global', f='sum((x[k] - k)^2, k, 1, 5)', lower='\n'.join(['-10']*5), upper='\n'.join(['10']*5), method=m, generations='400')['minimum value'], 1e-3)
    def test_equation_editor_with_the_imaginary_unit(self):
        t = latex.to_text(r'\frac{e^{iz}}{z}', ['z']); self.assertAlmostEqual(expr.compile_expr(t, ['z'])(1 + 2j), expr.compile_expr('exp(1i*z)/z', ['z'])(1 + 2j))
        self.assertEqual(expr.compile_expr('i + 1', ['i'])(2), 3)
    def test_table_and_graph(self):
        r = json.loads(api.handle('sweep', {'id': 'boost_tgamma', 'values': {'z': '4.5'}, 'variable': 'z', 'a': '1', 'b': '5', 'n': '4'}))['ok']; self.assertEqual([q[1] for q in r['outputs'][0]['v']], [1, 1, 2, 6, 24])
        self.assertIn('ok', json.loads(api.handle('sweep', {'id': 'dbesj0', 'values': {'X': '2'}, 'variable': 'X'})))
    def test_errors_are_explained(self):
        self.assertIn('error', json.loads(api.handle('run', {'id': 'boost_beta_pdf', 'values': dict(x='2', a='1', b='1')})))
        self.assertRaises((ValueError, ArithmeticError), out, 'boost_interpolate', x='1\n2\n3\n4', y='1\n2')
    def test_independent_of_the_gpl_part(self):
        for p in [ROOT / 'src/nmlib/boostrun.py', *(ROOT / 'src/nmlib/boost').rglob('*.py')]: self.assertIsNone(re.search(r'gslrun|gslforms|nmlib\.gsl', p.read_text(encoding='utf-8')), p)
    def test_licence_notices(self):
        self.assertIn('Boost Software License', (ROOT / 'src/nmlib/boost/LICENSE_1_0.txt').read_text())
        for p in (ROOT / 'src/nmlib/boost').rglob('*.py'):
            if p.name not in ('__init__.py', '_rt.py', '_own.py', 'api.py'): self.assertIn('Boost Software License, Version 1.0', p.read_text(encoding='utf-8')[:3000], p)
if __name__ == '__main__': unittest.main()
