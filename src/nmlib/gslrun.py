"""Runs the translated GNU Scientific Library from named values, for the forms and for the calculator.

This file is part of Numerical_Methods_Library.  It uses the GNU Scientific Library, translated to Python,
and is distributed under the GNU General Public License, version 3 or later."""
import importlib, json, math, os
from . import expr
HERE = os.path.dirname(os.path.abspath(__file__))
def _load(n):
    with open(os.path.join(HERE, 'data', n), encoding='utf-8') as f: return json.load(f)
CATALOG = _load('gsl.json') if os.path.isdir(os.path.join(HERE, 'gsl')) else {}; _where = _docs = None
def documentation():
    global _docs
    if _docs is None: _docs = _load('gsl_docs.json')
    return _docs

class Library:
    """attribute access to every translated function: g.gsl_sf_gamma"""
    def __getattr__(self, name):
        global _where
        if _where is None: _where = _load('gsl_index.json')
        if name not in _where: raise AttributeError(name)
        m = _where[name]
        v = getattr(importlib.import_module(__package__ + '.gsl.' + m), name + '_' if name in ('lambda',) else name)
        setattr(self, name, v); return v
    def struct(self, name, *a): return getattr(importlib.import_module(__package__ + '.gsl._types'), name)(*a)
g = Library()
class Problem(ArithmeticError): pass
# ---------------------------------------------------------------- vectors, matrices and their Python lists
def vec(x, n=None):
    n = len(x) if n is None else n
    if n < 1: raise ValueError('A vector is empty')
    v = g.gsl_vector_alloc(n); v.data[0][:len(x)] = [float(a) for a in x]; return v
def lst(v): b, o = v.data; return [b[o + i*v.stride] for i in range(v.size)]
def ivec(x): v = g.gsl_vector_int_alloc(max(len(x), 1)); v.data[0][:len(x)] = [int(a) for a in x]; return v
def cvec(x, n=None):
    n = len(x) if n is None else n; v = g.gsl_vector_complex_alloc(n)
    for i, z in enumerate(x): v.data[0][2*i] = complex(z).real; v.data[0][2*i+1] = complex(z).imag
    return v
def clst(v): b, o = v.data; return [complex(b[o + 2*i*v.stride], b[o + 2*i*v.stride + 1]) for i in range(v.size)]
def _rect(r, name='The matrix'):
    if not r or not r[0]: raise ValueError(name + ' is empty')
    if any(len(q) != len(r[0]) for q in r): raise ValueError(name + ' has rows of different lengths')
    return len(r), len(r[0])
def mat(r, n=None, m=None):
    if n is None: n, m = _rect(r)
    a = g.gsl_matrix_alloc(n, m)
    for i, q in enumerate(r): a.data[0][i*m:i*m + len(q)] = [float(x) for x in q]
    return a
def zmat(n, m): return mat([], n, m)
def rows(a): b, o = a.data; return [[b[o + i*a.tda + j] for j in range(a.size2)] for i in range(a.size1)]
def cmat(r, n=None, m=None):
    if n is None: n, m = _rect(r)
    a = g.gsl_matrix_complex_alloc(n, m)
    for i, q in enumerate(r):
        for j, z in enumerate(q): a.data[0][2*(i*m + j)] = complex(z).real; a.data[0][2*(i*m + j) + 1] = complex(z).imag
    return a
def crows(a): b, o = a.data; return [[complex(b[o + 2*(i*a.tda + j)], b[o + 2*(i*a.tda + j) + 1]) for j in range(a.size2)] for i in range(a.size1)]
def perm(x):
    n = len(x); p = g.gsl_permutation_calloc(n); p.data[0][:n] = [int(a) for a in x]
    if sorted(p.data[0][:n]) != list(range(n)): raise ValueError('A permutation of n elements holds the numbers 0 to n - 1')
    return p
def plst(p): return list(p.data[0][p.data[1]:p.data[1] + p.size])
def arr(x): return ([float(a) for a in x], 0)
def zeros(n): return ([0.0]*n, 0)
def func(f): return g.struct('gsl_function_struct', lambda x, p: f(x), None)
def rng(kind='mt19937', seed=0): r = g.gsl_rng_alloc(getattr(g, 'gsl_rng_' + kind)); g.gsl_rng_set(r, int(seed)); return r
def ok(status, *allowed):
    if status and status not in allowed: raise Problem(message(status))
    return status
def message(status):
    from .gsl import _err
    m = [r for c, r in _err.messages if r and '(' not in r]; t = _err.gsl_strerror(status); return (m[-1] + ' (' + t + ')' if m and m[-1] != t else t).capitalize()
# ---------------------------------------------------------------- user functions
def compile_user(text, sig):
    """text typed by the user -> Python function of plain numbers and lists (subscripts start at 1 in the text)"""
    a = sig['args']; names = [x['n'].lower() for x in a]
    if sig['kind'] == 'F' and all(x['k'] == 's' for x in a) and '\n' not in text.strip() and '=' not in text.replace('==', '').replace('<=', '').replace('>=', '').replace('!=', ''):
        f = expr.compile_expr(text, names)
        def h(*v):
            try: return float(f(*v))
            except ZeroDivisionError: return math.nan
            except OverflowError: return math.inf
        return h
    u = expr.compile_procedure(text, sig); ks = [x['k'] for x in a]
    return lambda *v: u(*[(x, 0) if k == 'a' else ([x], 0) for x, k in zip(v, ks)])
# ---------------------------------------------------------------- calling
def _scalar(v, t, engine): return engine.number(v, t)
def call(name, values):
    from . import engine; from .gsl import _err
    c = CATALOG[name]; vals = {k.lower(): v for k, v in values.items()}; a = []
    for f in c['args']:
        v = vals.get(f['n'].lower())
        if f['k'] == 'f':
            s = str(v or '').strip('\n')
            if not s.strip():
                if f.get('opt'): a.append(None); continue
                raise ValueError('Type the function ' + f['n'])
            try: a.append(compile_user(s, f['sig']))
            except ValueError as e: raise ValueError('%s: %s' % (f['n'], e))
        elif f['k'] == 'a':
            r = [q for q in engine._cells(v if v is not None else []) if q]
            try: r = [[engine.number(x, f['t']) for x in q] for q in r]
            except ValueError as e: raise ValueError('%s: %s' % (f['n'], e))
            if len(f['d']) == 1: r = [x for q in r for x in q]
            else:
                if r: _rect(r, f['n'])
            if not r and not f.get('opt'): raise ValueError('Fill the table ' + f['n'])
            a.append(r)
        else:
            if v is None or v == '': raise ValueError('Enter a value for ' + f['n'])
            if 'choices' in f:
                if v not in f['choices']: raise ValueError('%s must be one of %s' % (f['n'], ', '.join(f['choices'])))
                a.append(v)
            else:
                try: x = engine.number(v, f['t'])
                except ValueError as e: raise ValueError('%s: %s' % (f['n'], e))
                if f.get('u') and x < 0: raise ValueError(f['n'] + ' cannot be negative')
                if f['t'] == 'I' and abs(x) > 10**7: raise ValueError(f['n'] + ' is too large')
                a.append(x)
    _err.messages.clear(); _err.gsl_set_error_handler_off()
    try: r = direct(name, c, a) if 'prog' in c else handmade(name)(*a)
    except Problem: raise
    except ZeroDivisionError: raise ArithmeticError('Division by zero: the data are outside the domain of the method')
    except (AttributeError, TypeError, IndexError) as e: raise ArithmeticError(message(4) if _err.messages else 'The input is not valid for this function (%s)' % e)
    out = []
    for k, v in r.items():
        if isinstance(v, bool): v = int(v)
        o = {'n': k}
        if isinstance(v, Table): o.update(k='m', t='D', v=v.rows, columns=v.columns)
        elif isinstance(v, (list, tuple)) and v and isinstance(v[0], (list, tuple)): o.update(k='m', v=[list(q) for q in v])
        elif isinstance(v, (list, tuple)): o.update(k='a', v=[[x] for x in v])
        else: o.update(k='s', v=v)
        f = v if o['k'] == 's' else next((x for q in o['v'] for x in q), 0.0); every = [f] if o['k'] == 's' else [x for q in o['v'] for x in q]
        o.setdefault('t', 'S' if isinstance(f, str) else 'C' if any(isinstance(x, complex) for x in every) else 'I' if all(isinstance(x, int) for x in every) else 'D')
        if o['t'] == 'C': o['v'] = complex(v) if o['k'] == 's' else [[complex(x) for x in q] for q in o['v']]
        if o['k'] != 's' and not o['v']: continue
        out.append(o)
    seen = []
    for code, text in _err.messages:
        t = _err.gsl_strerror(code) if '(' in text else text
        if t not in seen: seen.append(t)
    return {'routine': name, 'outputs': out, 'messages': seen[-6:]}
class Table:
    def __init__(self, columns, rows): self.columns = columns; self.rows = [list(r) for r in rows]
def handmade(name):
    from . import gslforms
    return gslforms.FORMS[name][-1]
def direct(name, c, a):
    """functions whose arguments follow directly from the form; `prog` says how each C argument is made"""
    v = dict(zip([f['n'] for f in c['args']], a)); P = []; after = []; low = {k.lower(): x for k, x in v.items()}
    for q in c['prog']:
        k = q[0]
        if k == 's': P.append(float(v[q[1]]) if q[2] == 'D' else [complex(v[q[1]]).real, complex(v[q[1]]).imag] if q[2] == 'C' else int(v[q[1]]))
        elif k == 'k': P.append(q[1])
        elif k == 'c': P.append(q[2][v[q[1]]])
        elif k == 'V': P.append(vec(v[q[1]])); after.append((q, P[-1], lst))
        elif k == 'VC': P.append(cvec(v[q[1]])); after.append((q, P[-1], clst))
        elif k == 'M': P.append(mat(v[q[1]])); after.append((q, P[-1], rows))
        elif k == 'MC': P.append(cmat(v[q[1]])); after.append((q, P[-1], crows))
        elif k == 'P': P.append(perm(v[q[1]])); after.append((q, P[-1], plst))
        elif k == 'A': x = v[q[1]]; x = sorted(x) if q[3] else x; P.append(arr(x)); after.append((q, P[-1], lambda p: p[0]))
        elif k == 'len':
            n = {len(v[x]) for x in q[1]}
            if len(n) != 1: raise ValueError('The tables must have the same number of values')
            P.append(n.pop())
        elif k == 'w': P.append(zeros(10*len(v[q[1]]) + 10) if not q[2] else ([0]*(10*len(v[q[1]]) + 10), 0))
        elif k == 'R': P.append(g.struct('gsl_sf_result_struct')); after.append((q, P[-1], None))
        elif k == 'RE': P.append(g.struct('gsl_sf_result_e10_struct')); after.append((q, P[-1], None))
        elif k == 'O': P.append(([0.0 if q[2] == 'D' else 0], 0)); after.append((q, P[-1], None))
        elif k == 'OC': P.append(([0.0, 0.0], 0)); after.append((q, P[-1], None))
        elif k == 'T':
            n = int(eval(q[2], {'__builtins__': {}, 'max': max}, low))
            if not 0 < n < 20001: raise ValueError('The requested number of values is not valid')
            P.append(zeros(n)); after.append((q, P[-1], lambda p: p[0]))
        elif k == 'X': P.append(getattr(g, q[1])(*[int(eval(e, {'__builtins__': {}, 'max': max}, low)) for e in q[2]])); after.append((['P', 'result', 1], P[-1], plst))
    r = getattr(g, c['fn'])(*P); out = {}; ret = c['ret2']
    if ret == 'D': out['value'] = r
    elif ret == 'I': out['value'] = r
    elif ret == 'C': out['value'] = complex(*r)
    elif ret == 'status' and r and r not in (15, 16, 17): raise Problem(message(r))
    elif ret == 'bool': out['value'] = r
    for q, p, f in after:
        k = q[0]
        if k == 'R': out[q[1]] = p.val; out[q[2]] = p.err
        elif k == 'RE': out['mantissa'] = p.val; out['error estimate'] = p.err; out['power of ten'] = p.e10
        elif k == 'O': out[q[1]] = p[0][0]
        elif k == 'OC': out[q[1]] = complex(*p[0])
        elif q[2]: out[q[1]] = f(p)
    return out
def simple(name):
    """value-in, value-out version of a scalar function (used inside expressions)"""
    c = CATALOG[name]; from .gsl import _err; f = getattr(g, c['nat'])
    kinds = c['natargs']; n = sum(k != 'k' for k in kinds)
    def h(*x):
        if len(x) != n: raise expr.ExpressionError('%s needs %d argument(s)' % (name, n))
        _err.messages.clear(); _err.gsl_set_error_handler_off(); it = iter(x); a = []
        for k in kinds:
            if k == 'k': a.append(0); continue
            v = next(it)
            if k == 'C': a.append([complex(v).real, complex(v).imag])
            elif isinstance(v, complex): raise ValueError(name + ' needs real arguments')
            else: a.append(float(v) if k == 'D' else int(v))
        r = f(*a)
        if _err.messages and _err.messages[-1][0] in (1, 4, 11): raise ArithmeticError(_err.gsl_strerror(_err.messages[-1][0]).capitalize())
        return complex(*r) if isinstance(r, list) else r
    return h
