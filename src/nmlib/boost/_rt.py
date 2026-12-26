"""Run-time support of the translated Boost.Math functions: C++ arithmetic, containers and errors.

Part of Numerical_Methods_Library.  MIT License."""
import math, cmath, struct, re
from functools import cmp_to_key as _key0
_inf = math.inf; _nan = math.nan
# ---------------------------------------------------------------- errors
class _std_exception(ArithmeticError): pass
class _runtime_error(_std_exception): pass
class _logic_error(_std_exception): pass
class _domain_error(_logic_error): pass
class _invalid_argument(_logic_error): pass
class _out_of_range(_logic_error): pass
class _overflow_error(_runtime_error): pass
class _underflow_error(_runtime_error): pass
class _evaluation_error(_runtime_error): pass
class _rounding_error(_runtime_error): pass
class _Goto(Exception): pass
def _text(f, m, *v):
    f = (f or '').replace('boost::math::', '').replace('<%1%>', '').replace('%1%', '').replace('std::', '').replace('<double>', '')
    f = f.split('(')[0].strip(' :'); m = (m or 'Overflow').replace('%1%', repr(v[0]) if v else '')
    return ('%s: %s' % (f, m) if f else m)
def _raise_domain_error(f, m, *v): raise _domain_error(_text(f, m, *v))
def _raise_pole_error(f, m, *v): raise _domain_error(_text(f, m or 'Evaluation at a pole', *v))
def _raise_overflow_error(f, m=None, *v): raise _overflow_error(_text(f, m or 'The result is too large to be represented', *v))
def _raise_underflow_error(f, m=None, *v): return 0.0
def _raise_denorm_error(f, m, v): return v
def _raise_evaluation_error(f, m, *v): raise _evaluation_error(_text(f, m, *v))
def _raise_rounding_error(f, m, *v): raise _rounding_error(_text(f, m, *v))
def _raise_indeterminate_result_error(f, m, v=None, d=_nan): return d
def _throw(e=None): raise e
def _unsupported(n): raise _runtime_error('This option is not available: ' + n)
# ---------------------------------------------------------------- arithmetic
def _div(a, b):
    try: return a/b
    except ZeroDivisionError:
        if a != a or a == 0: return _nan
        return math.copysign(_inf, a)*math.copysign(1.0, b)
    except OverflowError: return _inf if (a > 0) == (b > 0) else -_inf
def _idiv(a, b): q = abs(a)//abs(b); return q if (a < 0) == (b < 0) else -q
def _imod(a, b): r = abs(a) % abs(b); return -r if a < 0 else r
def _int(x):
    try: return int(x)
    except (ValueError, OverflowError): return None
def _i32(x): v = _int(x); return v if v is not None and -2147483648 <= v <= 2147483647 else -2147483648
def _i64(x): v = _int(x); return v if v is not None and -9223372036854775808 <= v <= 9223372036854775807 else -9223372036854775808
_i128 = _i64; _i16 = _i32; _i8 = _i32
def _u32(x): return _i64(x) & 0xffffffff
def _u64(x): v = _int(x); return v & 0xffffffffffffffff if v is not None and v < 18446744073709551616 else 0x8000000000000000
def _u8(x): return _i32(x) & 255
def _u16(x): return _i32(x) & 65535
def _s32(x): return ((int(x) + 0x80000000) & 0xffffffff) - 0x80000000
def _s64(x): return ((int(x) + 0x8000000000000000) & 0xffffffffffffffff) - 0x8000000000000000
def _s16(x): return ((x + 0x8000) & 0xffff) - 0x8000
def _s8(x): return ((x + 0x80) & 0xff) - 0x80
def _s128(x): return x
def _f32(x):
    try: return float(struct.unpack('f', struct.pack('f', x))[0])
    except OverflowError: return math.copysign(_inf, x)
def _wrap(f, dom=_nan):
    def g(x):
        try: return f(x)
        except ValueError: return dom
        except OverflowError: return _inf
    return g
def _sqrt(x, _s=math.sqrt):
    try: return _s(x)
    except ValueError: return _nan
def _exp(x, _e=math.exp):
    try: return _e(x)
    except OverflowError: return _inf
def _log(x, _l=math.log):
    if x > 0: return _l(x)
    return -_inf if x == 0 else _nan
def _log2(x): return math.log2(x) if x > 0 else -_inf if x == 0 else _nan
def _log10(x): return math.log10(x) if x > 0 else -_inf if x == 0 else _nan
def _log1p(x): return math.log1p(x) if x > -1 else -_inf if x == -1 else _nan
def _expm1(x):
    try: return math.expm1(x)
    except OverflowError: return _inf
def _pow(x, y, _p=math.pow):
    try: return _p(x, y)
    except ValueError:
        if x == 0: return -_inf if math.copysign(1.0, x) < 0 and y == math.floor(y) and y % 2 == 1 else _inf
        return _nan
    except OverflowError: return -_inf if x < 0 and y % 2 == 1 else _inf
_sin, _cos, _tan, _asin, _acos, _atan = (_wrap(getattr(math, k)) for k in 'sin cos tan asin acos atan'.split()); _atan2 = math.atan2
_cosh = _wrap(math.cosh); _tanh = math.tanh; _asinh = math.asinh; _acosh = _wrap(math.acosh); _erf = math.erf; _erfc = math.erfc
def _sinh(x):
    try: return math.sinh(x)
    except OverflowError: return math.copysign(_inf, x)
def _atanh(x): return math.atanh(x) if -1 < x < 1 else math.copysign(_inf, x) if abs(x) == 1 else _nan
def _tgamma(x):
    try: return math.gamma(x)
    except ValueError: return _nan
    except OverflowError: return _inf
_lgamma = _wrap(math.lgamma, _inf); _cbrt = getattr(math, 'cbrt', lambda x: math.copysign(abs(x)**(1/3), x))
def _exp2(x): return _pow(2.0, x)
def _floor(x, _f=math.floor):
    try: return float(_f(x)) if x else x
    except (ValueError, OverflowError): return x
def _ceil(x, _f=math.ceil):
    try: r = float(_f(x))
    except (ValueError, OverflowError): return x
    return r if r else math.copysign(0.0, x)
def _trunc(x):
    try: r = float(int(x))
    except (ValueError, OverflowError): return x
    return r if r else math.copysign(0.0, x)
def _round(x):
    if x != x or x in (_inf, -_inf): return x
    r = float(math.floor(abs(x) + 0.5)) if abs(x) < 4503599627370496 else abs(x)
    if r - abs(x) > 0.5: r -= 1.0
    return math.copysign(r, x)
def _rint(x): return x if x != x or abs(x) == _inf else math.copysign(float(round(x)), x)
_nearbyint = _rint
def _lround(x): return int(_round(x))
_llround = _lround
def _fmod(x, y):
    try: return math.fmod(x, y)
    except ValueError: return _nan
def _remainder(x, y):
    try: return math.remainder(x, y)
    except ValueError: return _nan
def _ldexp(x, n, _l=math.ldexp):
    try: return _l(x, n)
    except OverflowError: return math.copysign(_inf, x)
_scalbn = _ldexp
def _frexp(x, p):
    m, e = math.frexp(x); p[0][p[1]] = e; return m
def _modf(x, p):
    f, i = math.modf(x) if abs(x) != _inf else (math.copysign(0.0, x), x); p[0][p[1]] = i; return f
def _ilogb(x): return -2147483648 if x == 0 or x != x else 2147483647 if abs(x) == _inf else math.frexp(x)[1] - 1
def _logb(x): return -_inf if x == 0 else _inf if abs(x) == _inf else x if x != x else float(math.frexp(x)[1] - 1)
_hypot = math.hypot; _copysign = math.copysign; _nextafter = math.nextafter
def _fma(a, b, c):
    try: return math.fma(a, b, c)
    except AttributeError: pass
    except (ValueError, OverflowError): return a*b + c
    if not (math.isfinite(a) and math.isfinite(b) and math.isfinite(c)): return a*b + c
    from fractions import Fraction
    r = Fraction(a)*Fraction(b) + Fraction(c)
    try: return float(r) if r else a*b + c
    except OverflowError: return _inf if r > 0 else -_inf
def _fmin(a, b): return b if a != a else a if b != b else min(a, b)
def _fmax(a, b): return b if a != a else a if b != b else max(a, b)
def _fdim(a, b): return a - b if a > b else 0.0
_fabs = abs
def _isnan(x): return x != x
def _isinf(x): return x == _inf or x == -_inf
def _isfinite(x): return -_inf < x < _inf
def _isnormal(x): return 2.2250738585072014e-308 <= abs(x) < _inf
def _fpclassify(x): return 0 if x != x else 1 if abs(x) == _inf else 2 if x == 0 else 3 if abs(x) < 2.2250738585072014e-308 else 4
def _signbit(x): return math.copysign(1.0, x) < 0
def _sign(x): return 0 if x == 0 else -1 if math.copysign(1.0, x) < 0 else 1
def _changesign(x): return -x
# ---------------------------------------------------------------- complex numbers
def _cdiv(a, b):
    """complex division with the scaling of the GNU compiler library"""
    if not isinstance(b, complex): return complex(_div(a.real, b), _div(a.imag, b))
    a = complex(a); A, B, c, d = a.real, a.imag, b.real, b.imag; big, tiny, up, big2 = 8.98846567431158e307, 2.2250738585072014e-308, 4503599627370496.0, 8.98846567431158e307*2.220446049250313e-16
    sw = abs(c) < abs(d)
    if sw: A, B, c, d = B, -A, d, -c       # (a + ib)/(c + id) = (b - ia)/(d - ic)
    m = abs(c)
    if m >= big: A, B, c, d = A*0.5, B*0.5, c*0.5, d*0.5
    if abs(c) < tiny: A, B, c, d = A*up, B*up, c*up, d*up
    elif abs(A) < tiny and abs(B) < big2 and abs(c) < big2 or abs(B) < tiny and abs(A) < big2 and abs(c) < big2: A, B, c, d = A*up, B*up, c*up, d*up
    r = _div(d, c); den = d*r + c
    if abs(r) > tiny: return complex(_div(B*r + A, den), _div(B - A*r, den))
    return complex(_div(d*_div(B, c) + A, den), _div(B - d*_div(A, c), den))
def _cw(f):
    def g(*a):
        try: return f(*a)
        except (ValueError, ZeroDivisionError): return complex(_nan, _nan)
        except OverflowError: return complex(_inf, _inf)
    return g
_csqrt, _cexp, _csin, _ccos, _ctan, _csinh, _ccosh, _ctanh, _casin, _cacos, _catan, _casinh, _cacosh, _catanh = (_cw(getattr(cmath, k)) for k in 'sqrt exp sin cos tan sinh cosh tanh asin acos atan asinh acosh atanh'.split())
def _clog(z): return cmath.log(z) if z else complex(-_inf, 0)
def _cpow(a, b):
    """power of a complex number, computed as in the GNU C++ library"""
    if not isinstance(b, complex):
        a = complex(a)
        if a.imag == 0 and a.real > 0: return complex(_pow(a.real, b))
        t = _clog(a); return _polar(_exp(b*t.real), b*t.imag)
    if a == 0: return 0j
    if not isinstance(a, complex): t = _log(a) if a > 0 else None; return _polar(_pow(a, b.real), b.imag*t) if t is not None else _cexp(b*_clog(complex(a)))
    return _cexp(b*_clog(a))
def _cnorm(z): return z.real*z.real + z.imag*z.imag if isinstance(z, complex) else z*z
def _conj(z): return z.conjugate()
def _carg(z): return cmath.phase(z)
def _re(z): return z.real
def _im(z): return z.imag
def _polar(r, t=0.0): return complex(r*math.cos(t), r*math.sin(t))
# ---------------------------------------------------------------- references, pointers and iterators
def _wr(p, v): p[0][p[1]] = v; return v
def _preinc(p, d): v = p[0][p[1]] + d; p[0][p[1]] = v; return v
def _postinc(p, d): v = p[0][p[1]]; p[0][p[1]] = v + d; return v
def _post(p, new): v = p[0][p[1]]; p[0][p[1]] = new; return v
def _padd(p, n): return (p[0], p[1] + n)
def _peq(a, b):
    if a is None or b is None: return a is b
    if isinstance(a, tuple) and isinstance(b, tuple): return a[1] == b[1] and (a[0] is b[0] or a[0][a[1]] is b[0][b[1]])
    return a is b
def _rit(p): return (p[0], p[1] - 1)
def _slice(a, b):
    if isinstance(a, tuple): return a[0][a[1]:b[1]] if b[1] >= a[1] else a[0][a[1]:(b[1] if b[1] >= 0 else None):-1]
    r = []
    while a != b: r.append(a); a += 1
    return r
def _swapr(a, b): a[0][a[1]], b[0][b[1]] = b[0][b[1]], a[0][a[1]]
def _swap(a, b):
    if isinstance(a, list): a[:], b[:] = b[:], a[:]
    else: a.__dict__, b.__dict__ = b.__dict__, a.__dict__
# ---------------------------------------------------------------- objects
_sh = {}
def _shared_of(c):
    if c not in _sh: _sh[c] = frozenset(x for k in c.__mro__ for x in k.__dict__.get('_shared', ()))
    return _sh[c]
def _cp(x):
    """copy of an object with the meaning of C++: members are copied, objects behind pointers are shared"""
    if type(x) is list:
        if not x or type(x[0]) in (float, int, bool, complex, tuple, str): return x[:]
        return [_cp(y) for y in x]
    if isinstance(x, _valarray): return _valarray(x)
    d = getattr(x, '__dict__', None)
    if d is None or type(x).__module__ == 'builtins' or callable(x) and not hasattr(type(x), '__call__') or isinstance(x, type(_cp)): return x
    n = object.__new__(type(x)); s = _shared_of(type(x))
    for k, v in d.items(): n.__dict__[k] = v if k in s else _cp(v)
    return n
def _asg(a, b):
    if isinstance(a, list): a[:] = b
    else: a.__dict__.update(b.__dict__)
    return a
def _agg(o, n, v):
    for k, x in zip(n, v): setattr(o, k, x)
    return o
# ---------------------------------------------------------------- standard library
class _Atomic:
    def __init__(self, v): self.v = v
    def load(self): return self.v
    def store(self, v): self.v = v
    def add(self, d): self.v += d; return self.v
    def fetch_add(self, d): r = self.v; self.v += d; return r
    def fetch_sub(self, d): r = self.v; self.v -= d; return r
    def exchange(self, v): r = self.v; self.v = v; return r
class _mutex:
    def lock(self): pass
    def unlock(self): pass
    def try_lock(self): return True
_recursive_mutex = _once_flag = _mutex
def _key(less): return _key0(lambda a, b: -1 if less(a, b) else 1 if less(b, a) else 0)
def _sort(a, b, less=None, x=None):
    if less is not None and not callable(less): a, b, less = b, less, x
    l = a[0]; s = l[a[1]:b[1]]; s.sort(key=_key(less) if less else None); l[a[1]:b[1]] = s
_stable_sort = _sort
def _nth_element(a, n, b, less=None): _sort(a, b, less)
_partial_sort = _nth_element
def _lower_bound(a, b, v, less=None):
    l, i, n = a[0], a[1], b[1] - a[1]
    while n > 0:
        h = n >> 1
        if (less(l[i + h], v) if less else l[i + h] < v): i += h + 1; n -= h + 1
        else: n = h
    return (l, i)
def _upper_bound(a, b, v, less=None):
    l, i, n = a[0], a[1], b[1] - a[1]
    while n > 0:
        h = n >> 1
        if not (less(v, l[i + h]) if less else v < l[i + h]): i += h + 1; n -= h + 1
        else: n = h
    return (l, i)
def _fill(a, b, v): a[0][a[1]:b[1]] = [v]*(b[1] - a[1])
def _fill_n(a, n, v): a[0][a[1]:a[1] + n] = [v]*n; return (a[0], a[1] + n)
def _fillall(l, v): l[:] = [_cp(v) for _ in l]
def _accumulate(a, b, s, op=None):
    for x in a[0][a[1]:b[1]]: s = op(s, x) if op else s + x
    return s
def _inner_product(a, b, c, s):
    for x, y in zip(a[0][a[1]:b[1]], c[0][c[1]:]): s = s + x*y
    return s
def _resize(l, n, z):
    if len(l) > n: del l[n:]
    else: l.extend([z() for _ in range(n - len(l))])
def _erase(l, p, q=None):
    if q is None: del l[p[1]]
    else: del l[p[1]:q[1]]
    return (l, p[1])
def _insert(l, p, a, b=None):
    if b is None: l.insert(p[1], a)
    elif isinstance(a, tuple): l[p[1]:p[1]] = a[0][a[1]:b[1]]
    else: l[p[1]:p[1]] = [b]*a
    return (l, p[1])
def _copy(a, b, c):
    if isinstance(c, tuple): c[0][c[1]:c[1] + b[1] - a[1]] = [_cp(x) for x in a[0][a[1]:b[1]]]; return (c[0], c[1] + b[1] - a[1])
    c.extend(a[0][a[1]:b[1]]); return c
def _reverse(a, b): a[0][a[1]:b[1]] = a[0][a[1]:b[1]][::-1]
def _iota(a, b, v): a[0][a[1]:b[1]] = [v + i for i in range(b[1] - a[1])]
def _transform(a, b, c, f, g=None):
    s = a[0][a[1]:b[1]]
    if g: s = [g(x, y) for x, y in zip(s, c[0][c[1]:])]; d = f
    else: s = [f(x) for x in s]; d = c
    if isinstance(d, tuple): d[0][d[1]:d[1] + len(s)] = s; return (d[0], d[1] + len(s))
    d.extend(s); return d
def _max_element(a, b, less=None): l = a[0][a[1]:b[1]]; return (a[0], a[1] + max(range(len(l)), key=l.__getitem__)) if l else b
def _min_element(a, b, less=None): l = a[0][a[1]:b[1]]; return (a[0], a[1] + min(range(len(l)), key=l.__getitem__)) if l else b
def _minmax_element(a, b): return [_min_element(a, b), (a[0], b[1] - 1 - max(range(b[1] - a[1]), key=a[0][a[1]:b[1]][::-1].__getitem__))]
def _is_sorted(a, b, less=None): l = a[0][a[1]:b[1]]; return all(not (less(y, x) if less else y < x) for x, y in zip(l, l[1:]))
class _Tail:
    """destination that grows at each assignment"""
    def __init__(self, l): self.l = l
    def __setitem__(self, k, v): self.l.extend(v) if isinstance(k, slice) else self.l.append(v)
def _back_inserter(l): return (_Tail(l), 0)
def _to_string(x): return '%f' % x if isinstance(x, float) else str(x)
def _less(a, b): return a < b
def _greater(a, b): return a > b
def _clamp(x, a, b): return a if x < a else b if b < x else x
def _count(a, b, v): return a[0][a[1]:b[1]].count(v)
def _find(a, b, v):
    for i in range(a[1], b[1]):
        if a[0][i] == v: return (a[0], i)
    return b
def _find_if(a, b, f):
    for i in range(a[1], b[1], 1 if b[1] >= a[1] else -1):        # also with reverse iterators
        if f(a[0][i]): return (a[0], i)
    return b
def _remove_if(a, b, f): s = [x for x in a[0][a[1]:b[1]] if not f(x)]; a[0][a[1]:a[1] + len(s)] = s; return (a[0], a[1] + len(s))
def _unique(a, b, f=None):
    s = []
    for x in a[0][a[1]:b[1]]:
        if not s or not (f(s[-1], x) if f else s[-1] == x): s.append(x)
    a[0][a[1]:a[1] + len(s)] = s; return (a[0], a[1] + len(s))
def _move(a, b, c): return _copy(a, b, c)
def _b_clzll(x): return 64 - x.bit_length()
def _b_ctzll(x): return (x & -x).bit_length() - 1
def _b_popcountll(x): return bin(x).count('1')
def _b_prefetch(*a): pass
def _sysconf(n): return -1
class _valarray(list):
    """array with arithmetic on all elements"""
    def __init__(self, x=()): list.__init__(self, [0.0]*x if isinstance(x, int) else x)
    def _op(self, o, f): return _valarray([f(x, y) for x, y in zip(self, o)] if isinstance(o, list) else [f(x, o) for x in self])
    def __add__(self, o): return self._op(o, lambda x, y: x + y)
    def __sub__(self, o): return self._op(o, lambda x, y: x - y)
    def __rsub__(self, o): return self._op(o, lambda x, y: y - x)
    def __mul__(self, o): return self._op(o, lambda x, y: x*y)
    __iadd__ = __add__; __isub__ = __sub__; __imul__ = __mul__; __rmul__ = __mul__
    def __abs__(self): return _valarray([abs(x) for x in self])
    def max_(self): return max(self)
    def sum_(self):
        s = self[0]
        for x in self[1:]: s += x
        return s
class _basic_ostringstream:
    """text of an error message; the name of the source file is left out"""
    def __init__(self, *a): self.s = []
    def str_(self): return re.sub(r'^\S+\.hpp:\d+:\w+[: ]*', '', ''.join(self.s)).strip()
    def precision(self, n=6): return n
def _out(o, x):
    if hasattr(o, 's'): o.s.append('%.17g' % x if isinstance(x, float) else str(x))
    return o
_cerr = None
class _Done:
    def __init__(self, v): self.v = v
    def get(self): return self.v
def _async(policy, f, *a): return _Done(f(*a))                 # threads run one after the other
class _thread:
    def __init__(self, f=None, *a):
        if f: f(*a)
    def join(self): pass
def _thread__hardware_concurrency(): return 1
# ---------------------------------------------------------------- random numbers, as in the GNU C++ library
class _mersenne_twister_engine:
    """64-bit Mersenne twister (mt19937_64)"""
    def __init__(self, s=5489): self.seed(s)
    def seed(self, s=5489):
        M = 0xffffffffffffffff; m = [s & M]
        for i in range(1, 312): m.append((6364136223846793005*(m[-1] ^ (m[-1] >> 62)) + i) & M)
        self.m = m; self.i = 312
    def __call__(self):
        if self.i >= 312:
            m = self.m
            for k in range(312):
                y = (m[k] & 0xffffffff80000000) | (m[(k + 1) % 312] & 0x7fffffff); m[k] = m[(k + 156) % 312] ^ (y >> 1) ^ (0xb5026f5aa96619e9 if y & 1 else 0)
            self.i = 0
        z = self.m[self.i]; self.i += 1; z ^= (z >> 29) & 0x5555555555555555; z ^= (z << 17) & 0x71d67fffeda60000; z ^= (z << 37) & 0xfff7eee000000000; return z ^ (z >> 43)
def _canon(g): r = float(g())*5.421010862427522e-20; return r if r < 1.0 else 0.9999999999999999
class _uniform_real_distribution:
    def __init__(self, a=0.0, b=1.0): self.a = a; self.b = b
    def __call__(self, g): return _canon(g)*(self.b - self.a) + self.a
class _normal_distribution:
    def __init__(self, m=0.0, s=1.0): self.m = m; self.s = s; self.v = None
    def __call__(self, g):
        if self.v is not None: r = self.v; self.v = None; return r*self.s + self.m
        while True:
            x = 2.0*_canon(g) - 1.0; y = 2.0*_canon(g) - 1.0; q = x*x + y*y
            if 0 < q <= 1.0: break
        k = math.sqrt(-2*math.log(q)/q); self.v = x*k; return y*k*self.s + self.m
class _cauchy_distribution:
    def __init__(self, a=0.0, b=1.0): self.a = a; self.b = b
    def __call__(self, g):
        while True:
            u = _canon(g)
            if u != 0.5: break
        return self.a + self.b*math.tan(3.1415926535897932384626433832795029*u)
__all__ = [k for k in dir() if k.startswith('_') and not k.startswith('__')]
