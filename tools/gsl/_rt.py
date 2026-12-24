"""Run-time support of the translated GNU Scientific Library: C arithmetic, typed memory and structures."""
import math as _m
_inf = _m.inf; _nan = _m.nan; _N = (None, 0)
_isnan = _m.isnan; _isfinite = _finite = _m.isfinite
def _isinf(x): return 0 if not _m.isinf(x) else 1 if x > 0 else -1
_atan = _m.atan; _tanh = _m.tanh; _asinh = _m.asinh; _erf = _m.erf; _erfc = _m.erfc; _atan2 = _m.atan2; _copysign = _m.copysign; _hypot = _m.hypot
_cbrt = getattr(_m, 'cbrt', lambda x: _m.copysign(abs(x)**(1/3), x)); _nextafter = _m.nextafter
def _dom(f):
    def g(x):
        try: return f(x)
        except (ValueError, OverflowError): return _nan
    return g
_sin = _dom(_m.sin); _cos = _dom(_m.cos); _tan = _dom(_m.tan); _asin = _dom(_m.asin); _acos = _dom(_m.acos); _acosh = _dom(_m.acosh); _sqrt = _dom(_m.sqrt)
def _exp(x):
    try: return _m.exp(x)
    except OverflowError: return _inf
def _exp2(x):
    try: return 2.0**x
    except OverflowError: return _inf
def _expm1(x):
    try: return _m.expm1(x)
    except OverflowError: return _inf
def _sinh(x):
    try: return _m.sinh(x)
    except OverflowError: return _m.copysign(_inf, x)
def _cosh(x):
    try: return _m.cosh(x)
    except OverflowError: return _inf
def _lg(f, z):
    def g(x):
        try: return f(x)
        except ValueError: return -_inf if x == z else _nan
    return g
_log = _lg(_m.log, 0); _log10 = _lg(_m.log10, 0); _log2 = _lg(_m.log2, 0); _log1p = _lg(_m.log1p, -1)
def _atanh(x):
    try: return _m.atanh(x)
    except ValueError: return _m.copysign(_inf, x) if abs(x) == 1 else _nan
def _tgamma(x):
    try: return _m.gamma(x)
    except OverflowError: return _inf
    except ValueError: return _m.copysign(_inf, x) if x == 0 else _nan
def _lgamma(x):
    try: return _m.lgamma(x)
    except (ValueError, OverflowError): return _inf
def _lgamma_r(x, p):
    p[0][p[1]] = 1 if x > 0 or _m.floor(x) % 2 == 0 else -1
    return _lgamma(x)
def _pow(x, y):
    try: return _m.pow(x, y)
    except OverflowError: return -_inf if x < 0 and y % 2 == 1 else _inf
    except ValueError:
        if x == 0: return _m.copysign(_inf, x) if y % 2 == 1 else _inf
        return _nan
def _fmod(x, y):
    try: return _m.fmod(x, y)
    except ValueError: return _nan
def _floor(x): return _m.copysign(float(_m.floor(x)), x) if -4503599627370496.0 < x < 4503599627370496.0 else x
def _ceil(x): return _m.copysign(float(_m.ceil(x)), x) if -4503599627370496.0 < x < 4503599627370496.0 else x
def _trunc(x): return _m.copysign(float(_m.trunc(x)), x) if -4503599627370496.0 < x < 4503599627370496.0 else x
def _rint(x): return _m.copysign(float(round(x)), x) if -4503599627370496.0 < x < 4503599627370496.0 else x
def _fmax(x, y): return x if y != y or x > y else y
def _fmin(x, y): return x if y != y or x < y else y
def _fabs(x): return abs(x)
def _ldexp(x, n):
    try: return _m.ldexp(x, n)
    except OverflowError: return _m.copysign(_inf, x)
def _frexp(x, p):
    f, e = _m.frexp(x); p[0][p[1]] = e; return f
def _modf(x, p):
    f, i = _m.modf(x); p[0][p[1]] = i; return f
_fma = getattr(_m, 'fma', None) or (lambda x, y, z: x*y + z)
def _fdiv(a, b):
    try: return a/b
    except ZeroDivisionError:
        if a == 0 or a != a: return _nan
        return _m.copysign(_inf, a)*_m.copysign(1.0, b)
def _idiv(a, b):
    q = a//b
    return q + 1 if q < 0 and q*b != a else q
def _imod(a, b): return a - b*_idiv(a, b)
def _int(x):
    try: return int(x)
    except (ValueError, OverflowError): return -2147483648
def _i32(x): return (x + 2147483648 & 4294967295) - 2147483648
def _i64(x): return (x + 9223372036854775808 & 18446744073709551615) - 9223372036854775808
# ---------------------------------------------------------------- memory
class _Buf(list):
    """list that remembers the structures placed inside it"""
    __slots__ = ('subs',)
class _Struct:
    __slots__ = ('_a', '_i', '_m')
    def _set(self, o):
        c = o.copy()
        for n in type(self).__slots__: setattr(self, n, getattr(c, n))
        return self
    def _zero(self): self.__init__(); return self
class _Mem:
    """memory of a void pointer; it receives its type when it is first converted"""
    __slots__ = ('size', 'obj', 'subs')
    def __init__(self, size): self.size = size; self.obj = None; self.subs = {}
def _pn(p, size, zero):
    """void pointer -> pointer to numbers"""
    if type(p) is _Mem:
        if p.obj is None: p.obj = (_Buf([zero]*max(p.size//size, 1)), 0)
        return p.obj
    if isinstance(p, _Struct): return _pn(_cptr(p, 0), size, zero)
    return p
def _ps(p, T):
    """void pointer -> pointer to a structure"""
    if type(p) is _Mem:
        if p.obj is None or (isinstance(p.obj, _Struct) and type(p.obj).__name__ != T.__name__): p.obj = T(); p.obj._m = p; p.subs = {}
        elif isinstance(p.obj, tuple): return _ps(p.obj, T)
        return p.obj
    if type(p) is tuple:
        b, o = p
        if type(b) is _Buf:
            if not hasattr(b, 'subs'): b.subs = {}
            if o not in b.subs: m = _Mem((len(b) - o)*8); b.subs[o] = m
            return _ps(b.subs[o], T)
        return b[o]
    return p
def _cptr(p, k):
    """pointer arithmetic in bytes"""
    if k == 0 and not isinstance(p, _Struct): return p
    if isinstance(p, tuple): return (p[0], p[1] + k//8)
    if isinstance(p, _Struct):
        m = getattr(p, '_m', None)
        if m is None: m = p._m = _Mem(1 << 16); m.obj = p
        p = m
    if p.obj is not None and isinstance(p.obj, tuple): return (p.obj[0], p.obj[1] + k//8)
    if k not in p.subs: p.subs[k] = _Mem(p.size - k)
    return p.subs[k]
def _un(p, size, zero):
    """view of the work space of a union as numbers of one kind"""
    if p is None: return None
    k = ('u', size)
    if k not in p.subs: p.subs[k] = ([zero]*max(p.size//size, 1), 0)
    return p.subs[k]
def _sarr(l):
    for i, x in enumerate(l): x._a = l; x._i = i
    return l
def _anew(T, n): return _sarr([T() for _ in range(max(n, 1))])[0]
def _padd(p, i): return p if i == 0 else p._a[p._i + i]
def _pdiff(p, q): return 0 if p is q else p._i - q._i
def _peq(a, b): return a is b or (a is not None and b is not None and type(a) is tuple and type(b) is tuple and a[0] is b[0] and a[1] == b[1]) or (type(a) is str and a == b)
def _cpy(d, s, n):
    if type(d) is _Mem: d = _pn(d, 8, 0.0)
    if type(s) is _Mem: s = _pn(s, 8, 0.0)
    a, i = d; b, j = s
    if type(b) is tuple or type(b) is list or isinstance(b, list): a[i:i+n] = b[j:j+n]
    else:
        for k in range(n): a[i+k] = b[j+k]
    return d
def _scpy(d, s, n):
    c = [_padd(s, k).copy() for k in range(n)]
    for k in range(n): _padd(d, k)._set(c[k])
    return d
def _vcpy(d, s, n):
    """memcpy between untyped pointers"""
    if type(s) is _Mem:
        if s.obj is None: return d
        s = s.obj
    if isinstance(s, _Struct):
        if type(d) is _Mem:
            if d.obj is None: d.obj = s.copy(); return d
            d = d.obj
        d._set(s); return d
    if type(d) is _Mem:
        if d.obj is None: d.obj = (_Buf([0]*max(d.size//8, len(s[0]) - s[1])), 0)
        d = d.obj
    c = n//8 if len(s[0]) - s[1] >= n//8 and not isinstance(s[0][s[1]], int) else min(len(s[0]) - s[1], len(d[0]) - d[1])
    d[0][d[1]:d[1]+c] = s[0][s[1]:s[1]+c]; return d
def _vzero(p):
    o = p.obj if type(p) is _Mem else p
    if o is None: return p
    if isinstance(o, _Struct): o._zero()
    else: o[0][:] = [0*x for x in o[0]]
    return p
def _fill(p, n, z): p[0][p[1]:p[1]+n] = [z]*n; return p
def _realloc(p, n, z):
    if type(p) is _Mem or (p is None and z is None): return _Mem(n)
    if p is None: return ([z]*n, 0)
    b = p[0]; k = n - (len(b) - p[1])
    if k > 0: b.extend([z]*k)
    return p
def _seta(o, n, v): setattr(o, n, v); return v
def _setb(b, i, v): b[i] = v; return v
def _binc(b, i, d, post): v = b[i]; b[i] = v + d; return v if post else v + d
def _ainc(o, n, d, post): v = getattr(o, n); setattr(o, n, v + d); return v if post else v + d
class _Field:
    """pointer to one member of a structure"""
    __slots__ = ('o', 'n')
    def __init__(self, o, n): self.o = o; self.n = n
    def __getitem__(self, i): return getattr(self.o, self.n)
    def __setitem__(self, i, v): setattr(self.o, self.n, v)
class _Glob:
    __slots__ = ('g', 'n')
    def __init__(self, g, n): self.g = g; self.n = n
    def __getitem__(self, i): return self.g[self.n]
    def __setitem__(self, i, v): self.g[self.n] = v
def _qsort(p, n, w, f):
    from functools import cmp_to_key
    b, o = p; c = [b[o+i*w:o+i*w+w] for i in range(n)]
    c.sort(key=cmp_to_key(lambda x, y: f((x, 0), (y, 0)))); b[o:o+n*w] = [v for x in c for v in x]
# ---------------------------------------------------------------- text
out = []
def _s(x): return x[0][x[1]] if type(x) is tuple else x
def _form(f, a):
    import re
    f = _s(f); f = re.sub(r'%([-+ #0]*[\d*]*(?:\.[\d*]+)?)(?:hh|h|ll|l|L|z|t|q)?([a-zA-Z%])', lambda m: '%' + m.group(1) + {'u': 'd', 'p': 's'}.get(m.group(2), m.group(2)), f)
    try: return f % tuple(_s(x) for x in a)
    except (TypeError, ValueError): return f + ' ' + repr(a)
def _printf(f, *a): out.append(_form(f, a)); return 0
def _puts(f): out.append(_s(f) + '\n'); return 0
def _fprintf(o, f, *a): return _printf(f, *a)
def _fputs(f, o): out.append(_s(f)); return 0
def _putchar(c): out.append(chr(c)); return 0
def _fputc(c, o): out.append(chr(c)); return 0
_putc = _fputc
def _fflush(*a): return 0
def _sprintf(b, f, *a): b[0][b[1]] = _form(f, a); return 0
def _snprintf(b, n, f, *a): return _sprintf(b, f, *a)
def _strcpy(d, s): d[0][d[1]] = _s(s); return d
def _strcat(d, s): d[0][d[1]] = (_s(d) or '') + _s(s); return d
def _strcmp(a, b): a, b = _s(a), _s(b); return (a > b) - (a < b)
def _strncmp(a, b, n): return _strcmp(_s(a)[:n], _s(b)[:n])
def _strlen(a): return len(_s(a))
def _getenv(a): return None
def _atoi(a): return int(_s(a))
_seed = [1]
def _srand(s): _seed[0] = s
def _rand(): _seed[0] = (_seed[0]*1103515245 + 12345) & 2147483647; return _seed[0]
def _exit(c=0): raise SystemExit(c)
def _abort(): raise SystemExit(134)
