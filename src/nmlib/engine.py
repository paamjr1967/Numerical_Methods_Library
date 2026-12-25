"""Generic, catalogue-driven access to every translated routine."""
import json, math, os, re, importlib, pkgutil
from decimal import Decimal
from . import _rt, expr
try: from . import gslrun                   # GNU GPL part; the program also works when its files are removed
except ImportError: gslrun = None
from . import boostrun

HERE = os.path.dirname(os.path.abspath(__file__))
def _load(n):
    with open(os.path.join(HERE, 'data', n), encoding='utf-8') as f: return json.load(f)
CATALOG = _load('catalog.json'); CLASSES = _load('gams.json'); EXAMPLES = _load('examples.json')
_docs = None
GSL = gslrun.CATALOG if gslrun else {}; BOOST = boostrun.CATALOG
MORE = {**GSL, **BOOST}                    # libraries whose names distinguish capitals and whose forms are complete problems
expr.CATALOG = CATALOG; expr.MORE = MORE
def runner(name): return boostrun if name in BOOST else gslrun
PAD = 5000

def docs(name):
    global _docs
    if _docs is None: _docs = _load('docs.json')
    return _docs.get(name.lower(), {})

def routine(name):
    name = name.lower()
    if name not in CATALOG: raise KeyError('Unknown routine ' + name)
    m = name + '_' if name in ('is', 'in', 'if', 'as', 'or') else name
    return getattr(importlib.import_module('nmlib.routines.' + m), m)

# ---------------------------------------------------------------- numbers
def number(x, t='D'):
    """text or number -> value of type I, R, D, C, L or S"""
    if t == 'S': return str(x)
    if t == 'L':
        if isinstance(x, str): return x.strip().lower() in ('true', 't', '.true.', '1', 'yes')
        return bool(x)
    if isinstance(x, str):
        s = x.strip()
        if not s: raise ValueError('empty numeric field')
        try: v = int(s) if t == 'I' else complex(s.replace(' ', '').replace('i', 'j')) if t == 'C' else float(s)
        except ValueError:
            try: v = expr.compile_expr(re.sub(r'(?<![\w.])(\d+\.?\d*(?:[eE][+-]?\d+)?)i\b', r'\1j', s) if t == 'C' else s)()
            except Exception as e: raise ValueError('"%s" is not a number' % x)
    else: v = x
    if isinstance(v, (list, tuple)) and len(v) == 2 and t == 'C': v = complex(*v)
    if t == 'I':
        if isinstance(v, float) and v != int(v): raise ValueError('%s must be an integer' % x)
        return int(v)
    if t == 'C': return complex(v)
    if isinstance(v, complex): raise ValueError('%s must be real' % x)
    return float(v)
def _elem(x, t):
    """array element; whole numbers stay integers because some workspaces hold both kinds"""
    v = number(x, t)
    return int(v) if t in 'RD' and v == v and abs(v) < 1e15 and v == int(v) and v else v

def fmt(x, style='standard', digits=6):
    """standard, fixed, scientific or engineering representation"""
    if isinstance(x, bool): return 'true' if x else 'false'
    if isinstance(x, str): return x
    if isinstance(x, complex): 
        b = fmt(abs(x.imag) if x.imag == x.imag else x.imag, style, digits); return '%s %s %si' % (fmt(x.real, style, digits), '-' if math.copysign(1, x.imag) < 0 else '+', b)
    if isinstance(x, int): return str(x)
    if x is None: return ''
    if x != x: return 'NaN'
    if math.isinf(x): return '∞' if x > 0 else '-∞'
    d = max(0, min(int(digits), 17))
    if style == 'fixed': return '%.*f' % (d, x)
    if style == 'scientific': return '%.*e' % (d, x)
    if style == 'engineering':
        if x == 0: return '%.*fe+00' % (d, 0)
        k = 3*math.floor(Decimal(repr(x)).adjusted()/3); m = Decimal(repr(x)).scaleb(-k); s = '%.*f' % (d, m)
        if abs(Decimal(s)) >= 1000: k += 3; s = '%.*f' % (d, m.scaleb(-3))
        return '%se%s%02d' % (s, '-' if k < 0 else '+', abs(k))
    return repr(x)

# ---------------------------------------------------------------- calling
def _dim(e, env):
    if e == '*': return None
    try: v = eval(e.lower(), {'__builtins__': {}, 'max': max, 'min': min, 'mod': lambda a, b: a % b, 'abs': abs}, env); return int(v)
    except Exception: return None

def _cells(v):
    """table (list of rows), flat list or text -> list of rows"""
    if isinstance(v, str):
        rows = [r for r in re.split(r'[\n]', v.strip()) if r.strip()]
        return [[c for c in re.split(r'[\t;]|,\s*|\s+', r.strip()) if c != ''] for r in rows]
    if not isinstance(v, (list, tuple)): return [[v]]
    return [list(r) if isinstance(r, (list, tuple)) else [r] for r in v]

def call(name, values):
    """Run one routine.  values maps argument names to numbers, tables or function text."""
    if name in MORE: return runner(name).call(name, values)
    name = name.lower(); c = CATALOG[name]; vals = {k.lower(): v for k, v in values.items()}; env = {}; refs = []; shape = {}
    for a in c['args']:
        n = a['n'].lower()
        if a['k'] == 's':
            v = vals.get(n)
            if v is None or v == '':
                if a['i'] != 'i': v = '' if a['t'] == 'S' else 0
                else: raise ValueError('Enter a value for %s' % a['n'])
            try: env[n] = number(v, a['t'])
            except ValueError as e: raise ValueError('%s: %s' % (a['n'], e))
            if a['t'] == 'S' and a['i'] != 'i': env[n] = env[n].ljust(80)
    for a in c['args']:
        n = a['n'].lower()
        if a['k'] == 's': refs.append(([env[n]], 0)); continue
        if a['k'] == 'f':
            s = str(vals.get(n) or '').strip()
            if s.startswith('@'): refs.append(_named(s[1:].strip()))
            elif not s and not a.get('sig'): refs.append(lambda *x: 0.0)
            elif not s: refs.append(_missing(a['n']))
            else:
                try: refs.append(expr.compile_procedure(s, a['sig']))
                except ValueError as e: raise ValueError('%s: %s' % (a['n'], e))
            continue
        rows = _cells(vals.get(n) if vals.get(n) is not None else []); rows = [r for r in rows if r]
        lo = [_dim(d[0], env) or 0 if d[0] != '1' else 1 for d in a['d']]; hi = [_dim(d[1], env) for d in a['d']]
        ext = [None if h is None else h - l + 1 for l, h in zip(lo, hi)]
        zero = {'I': 0, 'C': 0j, 'L': False, 'S': ' '*8}.get(a['t'], 0.0)
        try: tab = [[_elem(x, 'C' if 'cx' in a else a['t']) for x in r] for r in rows]
        except ValueError as e: raise ValueError('%s: %s' % (a['n'], e))
        if len(a['d']) == 1:
            flat = [x for r in tab for x in r]
            if 'cx' in a: flat = [q for x in flat for q in (x.real, x.imag)]
            data = flat + [zero]*PAD
            if ext[0] and ext[0] > len(data): data += [zero]*(ext[0] - len(data))
        else:
            ld = ext[0] if ext[0] and ext[0] > 0 else max(len(tab), 1)
            if len(tab) > ld: raise ValueError('%s has %d rows but its leading dimension is %d' % (a['n'], len(tab), ld))
            nc = max([len(r) for r in tab] + [1]); size = max(ld*nc, 1)
            for e in ext[1:]: size = max(size, ld*(e or 1))
            data = [zero]*(size + PAD)
            for i, r in enumerate(tab):
                for j, x in enumerate(r): data[i + j*ld] = x
            shape[n] = (ld, len(tab), nc)
        refs.append((data, 0))
    io = _rt._io; io.reset(); _errors()
    if name.lstrip('d')[:1] == 'x' and not name.startswith('xer') and name not in ('xset', 'dxset'):
        for p in ('xset', 'dxset'): routine(p)(([0], 0), ([0], 0), ([0.0], 0), ([0], 0), ([0], 0))
    try: r = routine(name)(*refs)
    except _rt.LibraryError as e: raise ArithmeticError(('\n'.join(l.strip(' *') for l in io.log if l.strip(' *')) or str(e)))
    except ZeroDivisionError: raise ArithmeticError('Division by zero: the data are outside the domain of the method')
    except IndexError: raise ArithmeticError('A dimension argument is not consistent with the size of an array')
    except (TypeError, UnboundLocalError) as e: raise ArithmeticError('The input is not valid for this routine (%s)' % e)
    out = []; real = lambda x: float(x) if type(x) is int else x
    if c['kind'] == 'F': out.append({'n': c['name'], 'k': 's', 't': c['ret'], 'v': r, 'role': 'Function value'})
    for a, ref in zip(c['args'], refs):
        if a['k'] == 'f' or a['i'] == 'i': continue
        n = a['n'].lower()
        if a['k'] == 's':
            v = ref[0][0]; out.append({'n': a['n'], 'k': 's', 't': a['t'], 'v': v.rstrip() if isinstance(v, str) else v}); continue
        d = ref[0]; env2 = {**env, **{b['n'].lower(): q[0][0] for b, q in zip(c['args'], refs) if b['k'] == 's'}}
        ext = [None if (h := _dim(x[1], env2)) is None else h - (_dim(x[0], env2) or 0) + 1 for x in a['d']]
        given = len([1 for r in _cells(vals.get(n) or []) for _ in r])
        if len(a['d']) == 1:
            m = ext[0] if a['d'][0][1] != '1' else None
            if m is None and 'dd' in a: m = _dim(a['dd'], env2)
            if m is None or m < 0: m = max(given, min(_last(d), 5000))
            if 'cx' in a: m = max(given, -(-_last(d)//2)); out.append({'n': a['n'], 'k': 'a', 't': 'C', 'v': [[complex(d[2*i], d[2*i+1])] for i in range(min(m, 2000))], 'cut': m > 2000}); continue
            out.append({'n': a['n'], 'k': 'a', 't': a['t'], 'v': [[x] for x in d[:min(m, 5000)]], 'cut': m > 5000})
        else:
            ld = shape[n][0]; nr = min(ld, 400); last = _last(d); nc = ext[1] if len(ext) == 2 and ext[1] else max(shape[n][2] if given else 0, -(-last//ld))
            if len(ext) > 2: nc = max(nc, -(-last//ld))
            nc = max(min(nc, 400), 1); rows = [[d[i + j*ld] if i + j*ld < len(d) else 0 for j in range(nc)] for i in range(nr)]
            while len(rows) > max(1, shape[n][1]) and not any(rows[-1]): rows.pop()
            out.append({'n': a['n'], 'k': 'm', 't': a['t'], 'v': rows})
    for o in out:
        if o['t'] in 'RD' and o['k'] != 's': o['v'] = [[real(x) for x in r] for r in o['v']]
    return {'routine': c['name'], 'outputs': out, 'messages': [l.strip() for l in io.log if l.strip(' *')]}

def _last(d):
    for i in range(len(d) - 1, -1, -1):
        if d[i]: return i + 1
    return 0
def _missing(n):
    def f(*a): raise ArithmeticError('The function %s was called but has not been typed' % n)
    return f
def _named(n):
    n = n.lower()
    for p in ('routines', 'checks'):
        if p == 'routines' and n not in CATALOG: continue
        try: return getattr(importlib.import_module('nmlib.%s.%s' % (p, n)), n)
        except ModuleNotFoundError: pass
    raise ValueError('Unknown function @' + n)
def _errors():
    """recoverable library errors are reported as messages, not as exceptions"""
    from .routines.xsetf import xsetf; from .routines.xerclr import xerclr; from .routines.xermax import xermax
    xsetf(([1], 0)); xermax(([100000], 0)); xerclr()

_simple = {}
def simple(name):
    """value-in, value-out version of a FUNCTION routine (used inside expressions)"""
    if name in _simple: return _simple[name]
    c = CATALOG[name]
    if any(a['k'] != 's' for a in c['args']): raise expr.ExpressionError('%s needs tables or functions; open it from the library menu' % name)
    f = routine(name); ts = [a['t'] for a in c['args']]
    def g(*x):
        if len(x) != len(ts): raise expr.ExpressionError('%s needs %d argument(s)' % (name, len(ts)))
        _errors(); _rt._io.reset()
        try: return f(*[([number(v, t)], 0) for v, t in zip(x, ts)])
        except _rt.LibraryError as e: raise ArithmeticError(str(e))
    _simple[name] = g; return g
