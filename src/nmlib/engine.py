"""Generic, catalogue-driven access to every translated routine."""
import builtins, json, math, os, re, importlib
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
KIT = globals().get('__kit__')               # numerical type of this copy of the library; None is binary64 (see precision.py)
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
    return getattr(importlib.import_module(__package__ + '.routines.' + m), m)

# ---------------------------------------------------------------- numbers
def number(x, t='D'):
    """text or number -> value of type I, R, D, C, L or S"""
    if t == 'S': return str(x)
    if t == 'L':
        if isinstance(x, str): return x.strip().lower() in ('true', 't', '.true.', '1', 'yes')
        return bool(x)
    if type(x) is builtins.float and float is not builtins.float: x = repr(x)          # decimal text, read in the chosen numerical type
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
    r = float(v)
    if KIT is not None and r.isinf() and str(x).strip().lower().lstrip('+-') not in ('inf', 'infinity', '∞'): raise ValueError('%s is outside the range of %s' % (str(x).strip(), KIT.name))
    return r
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
    d = max(0, min(int(digits), 17 if KIT is None else KIT.T.max_digits10))
    if style == 'fixed': return format(x, '.%df' % d)
    if style == 'scientific': return format(x, '.%de' % d)
    if style == 'engineering':
        if x == 0: return '%.*fe+00' % (d, 0)
        q = Decimal(repr(x)); k = 3*(q.adjusted()//3); m = Decimal((q.is_signed(), q.as_tuple().digits, q.as_tuple().exponent - k)); s = format(m, '.%df' % d)
        if abs(Decimal(s)) >= 1000: k += 3; s = format(Decimal((m.is_signed(), m.as_tuple().digits, m.as_tuple().exponent - 3)), '.%df' % d)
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
    return _call(name, values) if KIT is None else _typed_call(name, values)
class _Names:
    """values by argument name; capitals count only when they distinguish two arguments, such as n and N"""
    def __init__(self, v, keys=False): self.v = {k: k for k in v} if keys else v; self.low = {k.lower(): x for k, x in self.v.items()}
    def get(self, n, default=None): return self.v[n] if n in self.v else self.low.get(n.lower(), default)
def _typed_call(name, values):
    """call in a numerical type other than binary64, with the number of digits that the constants of the method allow"""
    KIT.limit[0] = 999; key = name if name in MORE else name.lower(); fail = None
    if narrow(key): return _narrow_call(key, values)
    values, raised, least = _reachable(key, values)
    try: r = _call(name, values)
    except ArithmeticError as e: r = None; fail = e
    if r is None or KIT.limit[0] < KIT.T.digits10:
        v = _confirm(key, values, r)
        if v is not None:
            out = [{'n': 'value', 'k': 's', 't': 'C' if isinstance(v, complex) else 'D', 'v': v}] if r is None else r['outputs']; out[0]['v'] = v
            r = {'routine': key, 'outputs': [o for o in out if o['n'] != 'error estimate'], 'messages': [] if r is None else r['messages']}; KIT.limit[0] = 999
    if r is None: raise fail
    if raised: r['messages'].append('Increased to %s, the smallest tolerance that suits %s: %s.' % (fmt(least, 'scientific', 1), KIT.name, ', '.join(raised)))
    if not any(o['t'] in ('R', 'D', 'C') for o in r['outputs']): KIT.limit[0] = 999
    d = KIT.limit[0]; r['digits'] = min(d, KIT.T.digits10)
    if d < KIT.T.digits10: r['messages'].append('This method uses approximations or coefficients with about %d digits. The digits of the %s result after them are not reliable.' % (d, KIT.name))
    return r
TOLERANCES = {'epsabs', 'epsrel', 'tol', 'rtol', 'atol', 'rtolx', 'atolx', 'xtol', 'ftol', 'gtol', 're', 'ae', 'tolerance', 'gradient tolerance', 'gradient_tolerance'}
def _reachable(key, values):
    """tolerances below what the type can reach would make a method fail or never end; they become 64 times the machine precision"""
    c = MORE.get(key) or CATALOG[key]; low = _Names(values, True); out = dict(values); names = []; m = KIT.fpa.sqrt(KIT.T.epsilon) if key in ('boost_minimum_gradient', 'gsl_multimin_fdfminimizer') and KIT.T.digits10 < 10 else 64*KIT.T.epsilon
    def small(x):
        try: return 0 < builtins.float(str(x)) < m
        except ValueError: return 0 < number(x, 'D') < m
    for a in c['args']:
        k = low.get(a['n'])
        if k is None or a['n'].lower() not in TOLERANCES or a['t'] not in ('R', 'D') or a['i'] == 'o' or a['k'] == 'f': continue
        try:
            rows = [r for r in _cells(values[k]) if r] if values[k] not in (None, '') else []; bad = any(small(x) for r in rows for x in r)
        except (ValueError, ArithmeticError): continue
        if bad: out[k] = m if a['k'] == 's' else [[m if small(x) else x for x in r] for r in rows]; names.append(a['n'])
    return out, names, m
def narrow(key):
    """special functions, distributions and random numbers are not calculated with 3 to 7 digits: binary64 is used and the result is rounded once"""
    if KIT.T.digits10 > 14: return False
    c = MORE.get(key) or CATALOG[key]; return any(x[0] == 'C' or x[:2] in ('L5', 'L6') for x in c['cat']) and key not in ('d1mach', 'r1mach', 'i1mach')
def _base():
    from . import precision
    return precision.engine()
def _narrow_call(key, values):
    c = MORE.get(key) or CATALOG[key]; low = _Names(values, True); q = dict(values); R = lambda x: [builtins.float(x.real), builtins.float(x.imag)] if isinstance(x, complex) else builtins.float(x)
    for a in c['args']:
        k = low.get(a['n'])
        if k is None or a['k'] == 'f' or a['t'] not in ('R', 'D', 'C') or 'choices' in a: continue
        try: q[k] = [[R(number(x, 'C' if 'cx' in a else a['t'])) for x in r] for r in _cells(values[k]) if r] if a['k'] == 'a' else values[k] if values[k] in (None, '') else R(number(values[k], a['t']))
        except ValueError as e: raise ValueError('%s: %s' % (a['n'], e))
    r = _base().call(key, q); T = KIT.T; u = KIT.rounded; f = lambda x: u(x) if type(x) is builtins.float else complex(u(x.real), u(x.imag)) if type(x) is builtins.complex else x
    for o in r['outputs']: o['v'] = f(o['v']) if o['k'] == 's' else [[f(x) for x in y] for y in o['v']]
    r['digits'] = T.digits10; r['messages'].append('Calculated in binary64 and rounded once to %s, because the method needs more digits or a wider range than this type has.' % KIT.name)
    if any(isinstance(x, KIT.fpa.Number) and x.isinf() for o in r['outputs'] if o['k'] == 's' and not o['n'].startswith('support') for x in [o['v']]): r['messages'].append('A result is larger than the largest number of %s.' % KIT.name)
    return r
def _confirm(key, values, r):
    """special function with all the digits of the type; a value of the translated routine confirms it"""
    from . import highprec
    if r is not None and KIT.T.digits10 > 17 and key not in highprec.names() and inverse(key) and r['outputs'][0]['k'] == 's':
        low = _Names(values); l = KIT.limit[0]; v = polish(key, [number(low.get(x['n']), x['t']) for x in MORE[key]['args']], r['outputs'][0]['v']); KIT.limit[0] = l; return v
    if key not in highprec.names() or r is not None and r['outputs'][0]['k'] != 's': return None
    c = MORE.get(key) or CATALOG[key]; low = _Names(values)
    try: a = [number(low.get(x['n'], 0), x['t']) for x in c['args']]
    except ValueError: return None
    if r is not None: return highprec.improve(KIT, key, a, r['outputs'][0]['v'])
    from . import precision
    try: v = precision.engine().call(key, {x['n']: str(b) for x, b in zip(c['args'], a)})['outputs'][0]['v']; return highprec.improve(KIT, key, a, complex(precision.text(v.real), precision.text(v.imag)) if hasattr(v, 'imag') and type(v) is builtins.complex else float(repr(v)))
    except (ArithmeticError, ValueError): return None
def inverse(name):
    """(function, density, sign) of a quantile function, or None"""
    if name.startswith('boost_') and name.endswith(('_quantile', '_isf')): b = name.rsplit('_', 1)[0]; r = b + ('_cdf' if name.endswith('_quantile') else '_sf'), b + '_pdf', 1 if name.endswith('_quantile') else -1
    elif name.startswith('gsl_cdf_') and name.endswith(('_Pinv', '_Qinv')): b = name[:-3]; r = b, name[:-5].replace('_cdf_', '_ran_') + '_pdf', 1 if name.endswith('_Pinv') else -1
    else: return None
    d = MORE.get(r[0].rsplit('_', 1)[0] + '_distribution', {}); return r if r[0] in MORE and r[1] in MORE and not d.get('disc') else None
def polish(name, a, x):
    """Newton steps that give a quantile all the digits of the type"""
    f, d, s = inverse(name); f, d = expr.lib_function(f), expr.lib_function(d); p, *q = a; e = KIT.T.epsilon
    if not isinstance(x, KIT.fpa.Number) or not x.isfinite(): return None
    for i in range(6):
        KIT.limit[0] = 999; g = d(x, *q)
        if not g: return None
        h = s*(f(x, *q) - p)/g; y = x - h
        if KIT.limit[0] < KIT.T.digits10 or not y.isfinite() or i == 0 and abs(h) > 1e-9*(abs(x) + e): return None
        if abs(h) <= 64*e*abs(y) or i > 2 and abs(h) <= 1e4*e*abs(y): return y
        x = y
    return None
def typed_simple(name, f):
    """scalar function used inside expressions: the digits are completed when the method has fewer than the type"""
    from . import highprec
    if narrow(name):
        b = _base(); h = b.expr.lib_function(name); R = lambda x: x if type(x) is int else builtins.complex(x) if isinstance(x, complex) else builtins.float(x)
        u = KIT.rounded
        def n(*x): v = h(*map(R, x)); return complex(u(v.real), u(v.imag)) if type(v) is builtins.complex else u(v) if type(v) is builtins.float else v
        return n
    if KIT.T.digits10 > 17 and name not in highprec.names() and inverse(name):
        def q(*x):
            old = KIT.limit[0]; KIT.limit[0] = 999; v = f(*x)
            if KIT.limit[0] < KIT.T.digits10 and not KIT.fast:
                l = KIT.limit[0]; w = polish(name, [float(b) for b in x], v)
                if w is not None: v = w
                KIT.limit[0] = l if w is None else 999
            KIT.limit[0] = min(old, KIT.limit[0]); return v
        return q
    if name not in highprec.names(): return f
    c = MORE.get(name) or CATALOG[name]; t = [x['t'] for x in c['args']]
    def g(*x):
        old = KIT.limit[0]; KIT.limit[0] = 999; v = f(*x)
        if KIT.limit[0] < KIT.T.digits10 and not KIT.fast:
            w = highprec.improve(KIT, name, [int(b) if k == 'I' else complex(b) if k == 'C' else float(b) for b, k in zip(x, t)], v)
            if w is not None: v = w; KIT.limit[0] = 999
        KIT.limit[0] = min(old, KIT.limit[0]); return v
    return g
def _call(name, values):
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
        a = (0, 0, 0.0, 0) if KIT is None else (2, min(KIT.bits, 120), float(2)**min(1021, KIT.T.emax - 1 if KIT.T.radix == 2 else KIT.T.emax*33//10 - 2), 31)
        for p in ('xset', 'dxset'): routine(p)(*[([v], 0) for v in a], ([0], 0))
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
        try: return getattr(importlib.import_module('%s.%s.%s' % (__package__, p, n)), n)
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
    _simple[name] = g if KIT is None else typed_simple(name, g); return _simple[name]
