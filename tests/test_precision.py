"""Tests of the numerical types of IEEE 754 and of the library in each of them.  MIT License."""
import json, math, operator, sys, unittest
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / 'src'))
import api
from nmlib import engine, fpa, precision
OTHER = [n for n in precision.FORMATS if n != 'binary64']
def example(k): return {a['n']: a['ex'] for a in engine.MORE[k]['args']} if k in engine.MORE else dict(engine.EXAMPLES[k])
def calc(s, t, **v): return json.loads(api.handle('calc', {'expression': s, 'type': t, 'vars': v}))
def leaves(r):
    for o in r['outputs']:
        for x in [o['v']] if o['k'] == 's' else [x for q in o['v'] for x in q]: yield o, x

class Arithmetic(unittest.TestCase):
    def test_parameters(self):
        want = {'binary16': (2, 11, -14, 15), 'binary32': (2, 24, -126, 127), 'binary64': (2, 53, -1022, 1023), 'binary128': (2, 113, -16382, 16383), 'binary256': (2, 237, -262142, 262143), 'decimal32': (10, 7, -95, 96), 'decimal64': (10, 16, -383, 384), 'decimal128': (10, 34, -6143, 6144)}
        for n, w in want.items(): T = getattr(fpa, n); self.assertEqual((T.radix, T.p, T.emin, T.emax), w)
    def test_against_mpfr(self):
        """operations and functions calculated by an independent implementation with GMP and MPFR"""
        ref = json.loads((ROOT / 'tests/fpa_reference.json').read_text()); ops = (operator.add, operator.sub, operator.mul, operator.truediv)
        for n, d in ref.items():
            T = getattr(fpa, n); w = lambda s: T.from_bits(int(s, 16))
            def same(r, s): return r.isnan() if s == 'nan' else r.bits() == int(s, 16) if T.radix == 2 else r == w(s) and r.signbit() == w(s).signbit()
            for x, y, *r in d['operations']:
                got = [f(w(x), w(y)) for f in ops] + [fpa.sqrt(w(x))]
                for g, s in zip(got, r): self.assertTrue(same(g, s), (n, x, y, str(g), s))
            for f, x, r in d['functions']: self.assertTrue(same(getattr(fpa, f)(w(x)), r), (n, f, x, r))
    def test_binary64_equals_python(self):
        T = fpa.binary64
        for a in (0.1, -2.5, 1e300, 3.0, 1e-310, 7.25e-200):
            for b in (0.3, 7.0, 1e-20, -1e8):
                for f in (operator.add, operator.sub, operator.mul, operator.truediv): self.assertEqual(float(f(T(a), T(b))), f(a, b))
        for x in (0.1, 1/3, 1e22, 1e16, 123456.789, 5e-324): self.assertEqual(float(str(T(x))), x); self.assertEqual(T(x).bits(), int.from_bytes(__import__('struct').pack('>d', x), 'big'))
    def test_special_values(self):
        for T in fpa.formats:
            inf, z = T('inf'), T(0); self.assertTrue((inf - inf).isnan()); self.assertTrue((z/z).isnan()); self.assertTrue((T(1)/z).isinf()); self.assertTrue((T(1)/-z).signbit()); self.assertTrue((T.largest*T(2)).isinf()); self.assertTrue(fpa.sqrt(T(-1)).isnan()); self.assertFalse(T('nan') == T('nan'))
            self.assertEqual(T(1) + T.epsilon/T(4), T(1)); self.assertGreater(T(1) + T.epsilon, T(1)); self.assertGreater(T.tiny, z); self.assertEqual(T.tiny/T(T.radix)/T(2), z); self.assertEqual(fpa.nextafter(T(1), inf), 1 + T.epsilon)
    def test_encoding(self):
        for n, h in (('binary16', '2e66'), ('binary32', '3dcccccd'), ('binary64', '3fb999999999999a'), ('binary128', '3ffb999999999999999999999999999a'), ('decimal32', '32000001'), ('decimal64', '31a0000000000001'), ('decimal128', '303e0000000000000000000000000001')): self.assertEqual(getattr(fpa, n)('0.1').bits_hex(), h); self.assertEqual(getattr(fpa, n).from_hex(h), getattr(fpa, n)('0.1'))
    def test_formats_are_not_mixed(self): self.assertRaises(TypeError, lambda: fpa.binary32(1) + fpa.binary128(1))
    def test_decimal_text(self): self.assertEqual(str(fpa.decimal128('0.1') + fpa.decimal128('0.2')), '0.3'); self.assertEqual(str(fpa.binary256('0.1')), '0.1')

class Library(unittest.TestCase):
    PI = '3.1415926535897932384626433832795028841971693993751058209749445923078164'
    def close(self, x, s, tol): self.assertTrue(abs(fpa.Fraction(str(x)) - fpa.Fraction(s)) <= abs(fpa.Fraction(s))*fpa.Fraction(tol), (str(x), s))
    def test_binary64_is_the_default(self):
        self.assertIs(precision.engine(), engine); self.assertIs(precision.real(), float); self.assertEqual(json.loads(api.handle('calc', {'expression': '0.1+0.2'}))['ok']['value'], 0.1 + 0.2)
    def test_every_number_belongs_to_the_type(self):
        """one form in eight: no binary64 value takes part in the calculation and none is returned"""
        ks = (sorted(engine.EXAMPLES) + list(engine.MORE))[::8]; fpa.STRICT = True
        try:
            for t in ('binary128', 'decimal128'):
                E = precision.engine(t); K = precision.kit(t); done = 0
                for k in ks:
                    with self.subTest(form=k, type=t):
                        try: r = E.call(k, example(k))
                        except ArithmeticError: continue
                        done += 1
                        for o, x in leaves(r): self.assertNotIsInstance(x, (float, complex), o['n'])
                self.assertGreater(done, len(ks)*0.97)
        finally: fpa.STRICT = False
    def test_linear_system(self):
        for t, tol in (('binary16', 1e-1), ('binary32', 1e-5), ('binary128', 1e-32), ('binary256', 1e-69), ('decimal32', 1e-5), ('decimal64', 1e-14), ('decimal128', 1e-32)):
            r = precision.engine(t).call('dgefs', {'A': [['4', '1'], ['2', '5']], 'LDA': 2, 'N': 2, 'V': [['1'], ['2']], 'ITASK': 1, 'IND': 0, 'WORK': '', 'IWORK': ''}); v = next(o['v'] for o in r['outputs'] if o['n'] == 'V')
            for x, s in zip(v, ('1/6', '1/3')): self.close(x[0], s, tol)
    def test_integration_and_root(self):
        for t, tol in (('binary32', 1e-5), ('binary128', 1e-31), ('binary256', 1e-66), ('decimal128', 1e-30)):
            v = calc('integral(4/(1+x^2), x, 0, 1)', t)['ok']; self.close(v['value'], self.PI, tol); v = calc('solve(x^2-2, x, 1, 2)', t)['ok']; self.close(v['value'], '1.41421356237309504880168872420969807856967187537694807317667973799073247846', tol)
    def test_special_functions(self):
        want = {'dgamma(0.5)': '1.77245385090551602729816748334114518279754945612238712821380778985291128459', 'gsl_sf_zeta(3)': '1.20205690315959428539973816151144999076498629234049888179227155534183820579', 'boost_lambert_w0(1)': '0.56714329040978387299996866221035554975381578718651250813513107922304579309', 'dbesj0(1)': '0.76519768655796655144971752610266322090927428975532524185554760208306816', 'gsl_cdf_ugaussian_P(0)': '0.5', 'boost_exponential_cdf(1,1)': '0.63212055882855767840447622983853913255418886896823', 'erf(1)': '0.84270079294971486934122063508260925929606699796630290845993789783'}
        for t, tol in (('binary128', 1e-32), ('decimal128', 1e-32), ('binary256', 1e-49), ('decimal64', 1e-14), ('binary32', 1e-6), ('decimal32', 3e-6), ('binary16', 2e-3)):
            for s, w in want.items():
                if s.startswith('gsl') and not engine.GSL: continue
                with self.subTest(function=s, type=t): r = calc(s, t)['ok']; self.close(r['value'], w, tol); self.assertNotIn('digits', r)
    def test_names_that_differ_in_capitals(self):
        for t in ('binary256', 'binary128', 'binary32'): self.close(precision.engine(t).call('boost_hypergeometric_pdf', {'x': '6', 'r': '50', 'n': '60', 'N': '500'})['outputs'][0]['v'], '0.1804175203059268345324258061267103156096260519410507', 1e-6 if t == 'binary32' else 1e-32)
    def test_quantiles(self):
        for f, b in (('boost_gamma_quantile(p, 2, 3)', 'boost_gamma_cdf(q, 2, 3)'), ('gsl_cdf_beta_Pinv(p, 2, 3)', 'gsl_cdf_beta_P(q, 2, 3)'), ('boost_students_t_quantile(p, 5)', 'boost_students_t_cdf(q, 5)')):
            if f.startswith('gsl') and not engine.GSL: continue
            q = calc(f, 'binary128', p='0.3')['ok']; p = calc(b, 'binary128', q=q['value'])['ok']['value']; self.close(p, '0.3', 1e-31)
    def test_constants_keep_their_digits(self):
        c = json.loads((ROOT / 'src/nmlib/data/constants.json').read_text())
        g = ROOT / 'src/nmlib/data/gsl_constants.json'
        if g.exists(): c['gsl'] = json.loads(g.read_text())
        for d in c.values():
            for k, v in d.items():
                if k == '0.3818300505051889': continue                       # misprint of the original (QK15W), corrected in the types with more digits
                self.assertLessEqual(abs(fpa.Fraction(v) - fpa.Fraction(float(k))), abs(fpa.Fraction(v))*fpa.Fraction(1, 10**(min(precision._figures(k), 15) - 1)), k)
        K = precision.kit('binary256'); self.close(K.constant(math.pi, 'routines')[0], self.PI, 1e-69); self.assertEqual(K.constant(2.0**-52, 'gsl')[0], K.T.epsilon); self.assertEqual(K.constant(1.7976931348623157e308, 'boost')[0], K.T.largest); self.assertEqual(str(K.constant(0.1, 'gsl')[0]), '0.1')
    def test_gauss_kronrod_rules(self):
        E = precision.engine('binary256'); T = precision.real('binary256')
        for n, d in ((15, 22), (21, 30), (31, 46), (41, 60), (51, 76), (61, 90)):
            f = getattr(precision.load('binary256', 'routines.dqk%d' % n), 'dqk%d' % n); o = [([T(0)], 0) for _ in range(4)]; f(lambda r: r[0][r[1]]**d, ([T(0)], 0), ([T(1)], 0), *o); self.close(o[0][0][0], '1/%d' % (d + 1), 1e-69)
    @unittest.skipUnless(engine.GSL, 'the part converted from GSL was removed')
    def test_limited_digits_are_reported(self):
        r = json.loads(api.handle('run', {'id': 'gsl_sf_mathieu_a', 'values': example('gsl_sf_mathieu_a'), 'type': 'binary128'}))['ok']; self.assertEqual(r['digits'], 16); self.assertIn('about 16 digits', r['messages'][-1])
        r = json.loads(api.handle('run', {'id': 'gsl_sf_mathieu_a', 'values': example('gsl_sf_mathieu_a'), 'type': 'binary32'}))['ok']; self.assertIn('rounded once', r['messages'][-1])
    def test_tolerances_suit_the_type(self):
        for t in ('binary16', 'binary32', 'decimal32'): r = precision.engine(t).call('boost_quad_gauss_kronrod', example('boost_quad_gauss_kronrod')); self.assertIn('smallest tolerance', r['messages'][-1]); self.assertAlmostEqual(float(r['outputs'][0]['v']), 1.2533141373155, 2)
    def test_bisection_ends_in_decimal(self):
        for k in ('bisect', 'tridib', 'tsturm'): self.assertTrue(precision.engine('decimal64').call(k, example(k))['outputs'])
    def test_input_keeps_its_digits(self):
        s = '0.1234567890123456789012345678901234'
        for t in ('binary128', 'decimal128'): self.assertEqual(calc(s, t)['ok']['value'], s)
        self.assertEqual(calc('0.1+0.2', 'decimal32')['ok']['value'], '0.3'); self.assertEqual(calc('1/3', 'decimal32')['ok']['value'], '0.3333333'); self.assertIn('outside the range', json.loads(api.handle('run', {'id': 'dgamma', 'values': {'X': '1e9'}, 'type': 'binary16'}))['error'])
    def test_machine_constants(self):
        for t in OTHER: E = precision.engine(t); T = precision.real(t); self.assertEqual(E.call('d1mach', {'I': 4})['outputs'][0]['v'], T.epsilon); self.assertEqual(E.call('i1mach', {'I': 14})['outputs'][0]['v'], T.p); self.assertEqual(E.call('i1mach', {'I': 10})['outputs'][0]['v'], T.radix)
    def test_complex(self):
        for t in OTHER: v = calc('(1+2i)*(3-i)', t)['ok']; self.assertEqual([float(x) for x in v['value']], [5.0, 5.0])
        self.close(calc('sqrt(2i)', 'binary128')['ok']['value'][1], '1', 1e-33)

class Interface(unittest.TestCase):
    def test_routes(self):
        for n in ('types', 'encode'): self.assertIn('ok', json.loads(api.handle(n, {'value': '1/3'})))
        self.assertEqual([t['name'] for t in json.loads(api.handle('types', {}))['ok']['types']], list(precision.FORMATS)); self.assertIn('error', json.loads(api.handle('calc', {'expression': '1', 'type': 'binary80'})))
    @unittest.skipUnless(engine.GSL, 'the part converted from GSL was removed')
    def test_results_can_be_shown_again(self):
        for t in precision.FORMATS:
            r = json.loads(api.handle('run', {'id': 'gsl_linalg_LU_solve', 'values': example('gsl_linalg_LU_solve'), 'type': t}))['ok']; self.assertEqual(r['type'], t)
            for f in ('fixed', 'scientific', 'engineering', 'standard'): self.assertIn('ok', json.loads(api.handle('reformat', {'outputs': r['outputs'], 'format': f, 'digits': 30, 'type': t})))
    def test_graphs(self):
        for t in OTHER:
            r = json.loads(api.handle('plot2', {'expression': 'sin(x)', 'a': 0, 'b': 1, 'n': 10, 'type': t}))['ok']; self.assertAlmostEqual(r['curves'][0]['y'][-1], math.sin(1), 3)
            r = json.loads(api.handle('sweep', {'id': 'dgamma', 'variable': 'X', 'values': {'X': '2'}, 'n': 4, 'type': t}))['ok']; self.assertEqual(len(r['plot']['curves'][0]['y']), 5)
if __name__ == '__main__': unittest.main()
