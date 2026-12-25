"""Runs the translated Boost.Math library from named values, for the forms and for the calculator.

Part of Numerical_Methods_Library.  MIT License.  The folder boost holds the translated library, which is
distributed under the Boost Software License, Version 1.0."""
import json, math, os
from . import expr
HERE = os.path.dirname(os.path.abspath(__file__))
def _load(n):
    with open(os.path.join(HERE, 'data', n), encoding='utf-8') as f: return json.load(f)
CATALOG = _load('boost.json') if os.path.isdir(os.path.join(HERE, 'boost')) else {}

def function(name):
    """translated function with its Python arguments: numbers, lists, lists of rows and Python functions"""
    from .boost import api
    if name not in CATALOG: raise AttributeError(name)
    return getattr(api, name)
def compile_user(text, sig):
    """text typed by the user -> Python function of numbers and lists (subscripts start at 1 in the text).
    After an overflow or a division by zero the value is calculated again with infinities and NaN, as in C++."""
    f = _compile(text, sig, False); safe = []
    def h(*v):
        try: return f(*v)
        except (OverflowError, ZeroDivisionError):
            if not safe: safe.append(_compile(text, sig, True))
            return safe[0](*v)
    return h
def _compile(text, sig, ieee):
    a = sig['args']
    if sig['kind'] == 'S':                                            # x is given, the elements of the second list are assigned
        u = expr.compile_procedure(text, sig, ieee)
        def system(x): y = [math.nan]*len(x); u((list(x), 0), (y, 0)); return y
        return system
    if a[0]['k'] == 'a': u = expr.compile_procedure(text, sig, ieee); return lambda x: float(u((x, 0)))
    if '\n' in text.strip() or '=' in text.replace('==', '').replace('<=', '').replace('>=', '').replace('!=', ''):
        u = expr.compile_procedure(text, sig, ieee); return lambda *v: u(*[([x], 0) for x in v])
    f = expr.compile_expr(text, [x['n'] for x in a], ieee)
    return (lambda z: complex(f(z))) if a[0]['t'] == 'C' else (lambda *v: float(f(*v)))
def _names(v): return ', '.join(v)
def arguments(c, values):
    from . import engine
    r = []
    for f in c['args']:
        v = values.get(f['n']); label = f['n'].replace('_', ' ')
        try:
            if f['k'] == 'f':
                s = str(v or '').strip('\n')
                if s.strip(): r.append(compile_user(s, f['sig']))
                elif f.get('opt'): r.append(None)
                else: raise ValueError('Type the function')
            elif f['k'] == 'a':
                t = [[engine.number(x, f['t']) for x in q] for q in engine._cells(v if v is not None else []) if q]
                if not t and not f.get('opt'): raise ValueError('Fill the table')
                if len(f['d']) == 1: r.append([x for q in t for x in q])
                else:
                    if any(len(q) != len(t[0]) for q in t): raise ValueError('The rows have different lengths')
                    r.append(t)
            elif 'choices' in f:
                if v not in f['choices']: raise ValueError('Choose one of ' + _names(f['choices']))
                r.append(f['choices'].index(v))
            elif v is None or v == '':
                if not f.get('opt'): raise ValueError('Enter a value')
                r.append(math.nan)
            else:
                x = engine.number(v, f['t'])
                if f.get('u') and x < 0: raise ValueError('The value cannot be negative')
                if f['t'] == 'I' and abs(x) > 2147483647: raise ValueError('The value is too large')
                if f['t'] == 'D' and x != x: raise ValueError('The value is not a number')
                r.append(x)
        except (ValueError, ArithmeticError) as e: raise ValueError('%s: %s' % (label, e))
    return r
PROPERTIES = ('mean', 'median', 'mode', 'standard deviation', 'variance', 'skewness', 'kurtosis', 'excess kurtosis', 'support from', 'support to')
def call(name, values):
    """named values -> outputs of the form"""
    c = CATALOG[name]; a = arguments(c, values)
    if c.get('points'): a[c['points']] = min(a[c['points']], 5000)
    try: r = function(name)(*a)
    except ZeroDivisionError: raise ArithmeticError('Division by zero: the data are outside the domain of the method')
    except (AttributeError, TypeError, IndexError, ValueError, MemoryError) as e:
        if isinstance(e, expr.ExpressionError): raise
        raise ArithmeticError('The input is not valid for this function (%s)' % e)
    out = []
    if c['form'] == 'value': out.append({'n': 'value', 'k': 's', 't': 'C' if isinstance(r, complex) else 'D', 'v': r if isinstance(r, complex) else float(r)})
    elif c['form'] == 'distribution':
        for n, v in zip(PROPERTIES, r[0]):
            if v == v: out.append({'n': n, 'k': 's', 't': 'D', 'v': v})
        out.append({'n': 'distribution', 'k': 'm', 't': 'D', 'v': [list(q) for q in r[1:]], 'columns': ['x', 'probability' if c['disc'] else 'density', 'cumulative']})
    else:
        for o, v in zip(c['out'], r if c['tuple'] else [r]):
            if o['k'] != 's' and not v: continue
            q = {'n': o['n'], 'k': o['k'], 't': o['t'], 'v': v}
            if o['t'] == 'B': q.update(t='S', v='yes' if v else 'no')
            elif o['k'] == 'a': q['v'] = [[x] for x in v]
            elif o['k'] == 'm':
                w = len(v[0]); q['v'] = [list(x) for x in v]; h = o['columns']
                if w > len(h): d = (w - 1)//(len(h) - 1); h = h[:1] + ['%s%d' % (n, i + 1) for n in h[1:] for i in range(d)]      # systems with several variables
                q['columns'] = h
            if o['k'] == 'a' and all(isinstance(x, float) and x == int(x) for x in v if x == x and abs(x) < 1e15) and c.get('whole') and all(abs(x) < 1e15 for x in v): q.update(t='I', v=[[int(x)] for x in v])
            if o['k'] == 's' and v != v: continue
            out.append(q)
    return {'routine': name, 'outputs': out, 'messages': []}
def simple(name):
    """value-in, value-out version of a scalar function (used inside expressions)"""
    c = CATALOG[name]; f = function(name); t = [x['t'] for x in c['args']]
    def h(*x):
        if len(x) != len(t): raise expr.ExpressionError('%s needs %d argument(s)' % (name, len(t)))
        a = []
        for v, k in zip(x, t):
            if k == 'C': a.append(complex(v)); continue
            if isinstance(v, complex): raise ValueError(name + ' needs real arguments')
            if k == 'I':
                if v != int(v): raise ValueError(name + ' needs whole numbers')
                v = int(v)
            else: v = float(v)
            a.append(v)
        return f(*a)
    return h
def documentation(name):
    c = CATALOG[name]; L = [c['purpose']]
    if c.get('help'): L.append(c['help'])
    if 'nat' in c: L.append('In the calculator and inside other expressions: %s(%s)' % (name, ', '.join(x['n'] for x in c['args'])))
    if c['form'] == 'distribution': L.append('The parameters are followed by the number of points of the table.')
    L.append('In Python: from nmlib.boost import api; api.%s(%s)' % (name, ', '.join(x['n'] for x in c['args'])))
    L.append('HEADERS OF BOOST.MATH THAT ARE USED\n' + '\n'.join('boost/math/%s.hpp' % s for s in c['src']))
    return '\n\n'.join(L)
