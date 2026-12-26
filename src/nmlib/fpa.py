"""IEEE 754 arithmetic in binary16, binary32, binary64, binary128, binary256, decimal32, decimal64 and decimal128.

Every operation is computed exactly, or with guard digits, and rounded once to the selected format: to nearest,
ties to even.  Use text for decimal literals: binary128('0.1').  Python integers hold the binary formats and the
module decimal holds the decimal ones, so the arithmetic also runs in the browser of a phone.  Elementary functions
use mpmath.  Part of Numerical_Methods_Library.  MIT License."""
import cmath as _native_cmath
import decimal, math, operator, random, statistics
from builtins import float as _float, complex as _complex, pow as _builtin_pow
from decimal import Decimal, localcontext
from fractions import Fraction
from mpmath import libmp as _mp

__version__ = '1.0.0'
STRICT = False                  # True: a binary64 number that enters another format raises an error (used by the tests)
ZERO, NZERO, INF, NINF, NAN = 0, 1, 2, 3, 4      # kinds of a binary number whose significand is zero

def _round(m, n):
    """m/2**n rounded to an integer, ties to even"""
    q = m >> n; r = m - (q << n); h = 1 << (n - 1)
    return q + 1 if r > h or (r == h and q & 1) else q

class Number:
    """Base class of the eight formats.  Values are immutable.  Conversion between two formats is explicit.
    fraction() and to_decimal() give the exact stored value."""
    __slots__ = ()
    python = False              # True: errors are raised where Python raises them for float
    # ------------------------------------------------------------ inspection
    def fraction(self): return Fraction(*self.as_integer_ratio())
    def __repr__(self): return "%s('%s')" % (type(self).__name__, self)
    def __hash__(self):
        if not self.isfinite(): return hash(_float(str(self)))
        a, b = self.as_integer_ratio(); return hash(a) if b == 1 else hash(Fraction(a, b))
    @property
    def real(self): return self
    @property
    def imag(self): return type(self)(0)
    def conjugate(self): return self
    def is_integer(self): return self.isfinite() and self.as_integer_ratio()[1] == 1
    def __trunc__(self): return int(self)
    def __floor__(self): a, b = self._ratio(); return a//b
    def __ceil__(self): a, b = self._ratio(); return -(-a//b)
    def _ratio(self):
        if self.isfinite(): return self.as_integer_ratio()
        if self.isnan(): raise ValueError('cannot convert NaN to integer')
        raise OverflowError('cannot convert infinity to integer')
    def __int__(self): a, b = self._ratio(); return a//b if a >= 0 else -(-a//b)
    def __index__(self):
        if self.python: raise TypeError('%s cannot be interpreted as an integer' % type(self).__name__)
        n = int(self)
        if n != self.fraction(): raise TypeError('integral operand required')
        return n
    def __round__(self, n=None):
        if n is None: a, b = self._ratio(); return round(Fraction(a, b))
        return type(self)(round(self.fraction(), n)) if self.isfinite() else self
    def __float__(self):
        if not self.isfinite(): return _float(str(self))
        a, b = self.as_integer_ratio()
        if not a: return _float(str(self))
        try: return a/b
        except OverflowError: return math.inf if a > 0 else -math.inf
    def __format__(self, spec):
        if not spec: return str(self)
        import re
        m = re.fullmatch(r'(.?[<>=^])?([-+ ]?)(#?)(0?)(\d*)(,?)(?:\.(\d+))?([eEfFgG]?)', spec)
        if not self.isfinite() or not m: return format(self.to_decimal(), spec)
        k, d = m.group(8).lower(), 6 if m.group(7) is None else int(m.group(7))
        if not self: return format(Decimal(str(self)), spec)
        if k == 'f': n = max(self._exp10() + d + 3, 1); a, e = self._digits(n + 40)
        else: a, e = self._digits(max(d, 1) + (k != 'g') if k else self.max_digits10)
        if k == 'f' and not self._exact(a, e): a = a*10 + 1; e -= 1                 # sticky digit: the text is rounded once
        x = Decimal((int(self.signbit()), tuple(map(int, str(a))), e)); return format(x, spec)
    def _exact(self, a, e): return abs(self.fraction()) == Fraction(a)*Fraction(10)**e
    def _exp10(self):
        """decimal exponent of a finite value different from zero"""
        a, b = self.as_integer_ratio(); a = abs(a); k = int((a.bit_length() - b.bit_length())*0.30102999566398120)
        while not (a >= b*10**k if k >= 0 else a*10**-k >= b): k -= 1
        while (a >= b*10**(k + 1) if k + 1 >= 0 else a*10**(-k - 1) >= b): k += 1
        return k
    def _digits(self, n):
        """n significant decimal digits, rounded once: integer and exponent of ten"""
        a, b = self.as_integer_ratio(); a = abs(a); e = self._exp10() - n + 1
        if e >= 0: b *= 10**e
        else: a *= 10**-e
        q, r = divmod(a, b); q += 2*r > b or (2*r == b and q & 1)
        return (q//10, e + 1) if q >= 10**n else (q, e)
    # ------------------------------------------------------------ operators shared by all formats
    def _cast(self, x):
        if isinstance(x, Number) and type(x) is not type(self): raise TypeError('convert formats explicitly')
        return type(self)(x)
    def __pos__(self): return self
    def __divmod__(self, x):
        y = self._cast(x); T = type(self)
        if not y:
            if self.python: raise ZeroDivisionError('division by zero')
            return T('nan'), T('nan')
        if not self.isfinite() or y.isnan(): return T('nan'), T('nan')
        if y.isinf():
            if not self or self.signbit() == y.signbit(): return T(0), self
            return T(-1), y
        a, b = self.fraction(), y.fraction(); q = a//b; r = T(a - q*b); return T(q), r if r else copysign(r, y)
    def __rdivmod__(self, x): return divmod(self._cast(x), self)
    def __floordiv__(self, x): return divmod(self, x)[0]
    def __rfloordiv__(self, x): return divmod(self._cast(x), self)[0]
    def __mod__(self, x): return divmod(self, x)[1]
    def __rmod__(self, x): return divmod(self._cast(x), self)[1]
    def __pow__(self, x, mod=None):
        if isinstance(x, Complex) and mod is None: return NotImplemented
        if mod is not None: return _builtin_pow(operator.index(self), operator.index(x), operator.index(mod))
        return _power(self, self._cast(x))
    def __rpow__(self, x): return _power(self._cast(x), self)
    # ------------------------------------------------------------ interchange format
    def hex(self):
        if self.python:
            if not self.isfinite(): return str(self)
            a, b = self.as_integer_ratio(); s = '-' if self.signbit() else ''
            if not a: return s + '0x0.0p+0'
            a = abs(a); n = a.bit_length() - 1; e = n - b.bit_length() + 1; k = -n % 4; h = '%x' % (a << k); return '%s0x1.%sp%+d' % (s, h[1:].rstrip('0') or '0', e) if b & (b - 1) == 0 else str(self)
        return self.bits_hex()
    def bits_hex(self): return format(self.bits(), '0%dx' % (self.width//4))
    @classmethod
    def from_hex(cls, text):
        if len(text) != cls.width//4 or any(c not in '0123456789abcdefABCDEF' for c in text): raise ValueError('exact-width hexadecimal text required')
        return cls.from_bits(int(text, 16))
    def to_bytes(self, byteorder='big'): return self.bits().to_bytes(self.width//8, byteorder)
    @classmethod
    def from_bytes(cls, data, byteorder='big'):
        if len(data) != cls.width//8: raise ValueError('wrong byte count')
        return cls.from_bits(int.from_bytes(data, byteorder))
    @classmethod
    def _word(cls, word):
        word = operator.index(word)
        if not 0 <= word < 1 << cls.width: raise ValueError('word outside format width')
        return word
    def _mask(self, y):
        if isinstance(y, Number):
            if type(y) is not type(self): raise TypeError('different formats')
            return y.bits()
        return operator.index(y) & ((1 << self.width) - 1)
    def __and__(self, y): return self.from_bits(self.bits() & self._mask(y))
    def __or__(self, y): return self.from_bits(self.bits() | self._mask(y))
    def __xor__(self, y): return self.from_bits(self.bits() ^ self._mask(y))
    def __invert__(self): return self.from_bits(self.bits() ^ ((1 << self.width) - 1))
    __rand__, __ror__, __rxor__ = __and__, __or__, __xor__
    def _shift(self, n, left):
        n = operator.index(n)
        if n < 0: raise ValueError('negative shift')
        w = self.bits()
        return self.from_bits(0 if n >= self.width else (w << n) & ((1 << self.width) - 1) if left else w >> n)
    def __lshift__(self, n): return self._shift(n, True)
    def __rshift__(self, n): return self._shift(n, False)
    def rotl(self, n): n = operator.index(n) % self.width; return (self << n) | (self >> (self.width - n))
    def rotr(self, n): return self.rotl(-operator.index(n))
    def byteswap(self): return self.from_bytes(self.to_bytes(), 'little')
    def popcount(self): return self.bits().bit_count()

def _from(cls, x):
    """exact integer ratio, or a text for a special value, of any accepted argument"""
    if isinstance(x, _float):
        if STRICT and cls.width != 64 and x == x and x not in (math.inf, -math.inf) and x != int(x): raise TypeError('binary64 value %r in %s arithmetic' % (x, cls.__name__))
        return x.as_integer_ratio() if math.isfinite(x) and x else repr(x)
    if isinstance(x, Number): return x.as_integer_ratio() if x.isfinite() and x else str(x)
    if isinstance(x, int): return int(x), 1
    if isinstance(x, Fraction): return x.numerator, x.denominator
    if isinstance(x, str):
        s = x.strip().replace('_', '')
        try: x = Decimal(s)
        except decimal.InvalidOperation: raise ValueError('could not convert string to float: %r' % s)
    if isinstance(x, Decimal): return x
    if isinstance(x, (complex, Complex)): raise TypeError('cannot convert a complex number to a real one')
    if hasattr(x, 'as_integer_ratio'): return tuple(map(int, x.as_integer_ratio()))
    if hasattr(x, '__float__'): return _from(cls, _float(x))
    raise TypeError('cannot convert %s to %s' % (type(x).__name__, cls.__name__))

class Binary(Number):
    """significand m and exponent e: the value is m*2**e; when m is zero, e says which special value it is"""
    __slots__ = ('m', 'e', '_raw')
    radix = 2
    def __new__(cls, x=0):
        t = type(x)
        if t is cls: return x
        if t is int:
            if -cls._top < x < cls._top: r = _new(cls); r.m = x; r.e = 0; return r
            return cls._norm(x, 0)
        x = _from(cls, x)
        if isinstance(x, str): x = Decimal(x)
        if isinstance(x, Decimal):
            if x.is_nan(): return cls._special(NAN)
            if x.is_infinite(): return cls._special(NINF if x < 0 else INF)
            if not x: return cls._special(NZERO if x.is_signed() else ZERO)
            k = x.adjusted()
            if k > cls.emax: return cls._special(NINF if x < 0 else INF)
            if k < 2*(cls.emin - cls.p): return cls._special(NZERO if x < 0 else ZERO)
            s, d, q = x.as_tuple(); a = int(''.join(map(str, d))); a = -a if s else a; x = (a*10**q, 1) if q >= 0 else (a, 10**-q)
        return cls._quot(*x)
    @classmethod
    def _special(cls, k): r = _new(cls); r.m = 0; r.e = k; return r
    @classmethod
    def _quot(cls, a, b):
        """correctly rounded a/b for integers"""
        if not a: return cls._special(ZERO)
        if b & (b - 1) == 0: return cls._norm(a, 1 - b.bit_length())
        s = cls.p + 2 - abs(a).bit_length() + b.bit_length(); n = abs(a)
        if s > 0: n <<= s
        else: b <<= -s
        q, r = divmod(n, b); q = q << 1 | (r != 0); return cls._norm(-q if a < 0 else q, -s - 1)
    @classmethod
    def _norm(cls, m, e):
        """round m*2**e, with gradual underflow and overflow to infinity"""
        if not m: return cls._special(ZERO)
        n = max(m.bit_length() - cls.p, cls._qmin - e); s = m < 0
        if n > 0: m = _round(m, n) if n <= m.bit_length() + 1 else 0; e += n
        if not m: return cls._special(NZERO if s else ZERO)
        if e + m.bit_length() - 1 > cls.emax: return cls._special(NINF if s else INF)
        r = _new(cls); r.m = m; r.e = e; return r
    def as_integer_ratio(self):
        m, e = self.m, self.e
        if not m:
            if e == NAN: raise ValueError('cannot convert NaN to integer ratio')
            if e > 1: raise OverflowError('cannot convert Infinity to integer ratio')
            return 0, 1
        if e >= 0: return m << e, 1
        t = min((m & -m).bit_length() - 1, -e); return m >> t, 1 << (-e - t)
    def isfinite(self): return self.m != 0 or self.e < 2
    def isinf(self): return self.m == 0 and self.e in (2, 3)
    def isnan(self): return self.m == 0 and self.e == 4
    def signbit(self): return self.m < 0 or (self.m == 0 and self.e in (1, 3))
    def __bool__(self): return self.m != 0 or self.e > 1
    def __neg__(self):
        r = _new(type(self))
        if self.m: r.m = -self.m; r.e = self.e
        else: r.m = 0; r.e = _NEG[self.e]
        return r
    def __abs__(self): return -self if self.signbit() else self
    def __str__(self):
        if not self.m: return ('0.0', '-0.0', 'inf', '-inf', 'nan')[self.e]
        T = type(self); s = '-' if self.m < 0 else ''; x = abs(self)
        for n in range(max(T.digits10, 1), T.max_digits10 + 1):          # shortest text that gives the same number back
            a, e = x._digits(n); y = T(Decimal((0, tuple(map(int, str(a))), e)))
            if y == x: break
        d = str(a).rstrip('0'); k = e + len(str(a)) - 1                      # d[0].d[1:] times 10**k
        if -5 < k < max(16, T.digits10): return s + (d[:k+1].ljust(k + 1, '0') + '.' + (d[k+1:] or '0') if k >= 0 else '0.' + '0'*(-k - 1) + d)
        return s + d[0] + ('.' + d[1:] if len(d) > 1 else '') + 'e%s%02d' % ('-' if k < 0 else '+', abs(k))
    def to_decimal(self):
        """exact decimal value"""
        if not self.m: return Decimal(str(self))
        a, b = self.as_integer_ratio()
        with localcontext() as c: c.prec = decimal.MAX_PREC; c.Emin, c.Emax = decimal.MIN_EMIN, decimal.MAX_EMAX; k = b.bit_length() - 1; return Decimal(a*5**k).scaleb(-k)
    def _mpf(self, p=0): return _mp.from_man_exp(self.m, self.e) if self.m else (_mp.fzero, _mp.fzero, _mp.finf, _mp.fninf, _mp.fnan)[self.e]
    @classmethod
    def _of(cls, v):
        s, m, e, b = v
        if not m: return cls._special({_mp.finf: INF, _mp.fninf: NINF, _mp.fnan: NAN}.get(v, ZERO))
        return cls._norm(-int(m) if s else int(m), e)
    def bits(self):
        """interchange word"""
        try: return self._raw
        except AttributeError: pass
        w, f, m, e = self.width, self.p - 1, abs(self.m), self.e; s = int(self.signbit()) << (w - 1)
        if not m: return s | (0 if e < 2 else ((1 << (w - f - 1)) - 1) << f | (int(e == 4) << (f - 1)))
        k = f + 1 - m.bit_length(); k = min(k, e - self._qmin); m = m << k if k >= 0 else m >> -k; e -= k
        return s | (((e - self._qmin + 1) << f) + m - (1 << f) if m >> f else m)
    @classmethod
    def from_bits(cls, word):
        """number stored in an interchange word"""
        word = cls._word(word); f = cls.p - 1; top = (1 << (cls.width - f - 1)) - 1; x = word >> f & top; m = word & ((1 << f) - 1); s = word >> (cls.width - 1)
        if x == top: r = cls._special(NAN if m else NINF if s else INF)
        elif not x and not m: r = cls._special(NZERO if s else ZERO)
        else: r = _new(cls); r.m = -(m | (1 << f if x else 0)) if s else m | (1 << f if x else 0); r.e = max(x, 1) - 1 + cls._qmin
        r._raw = word; return r
_NEG = (1, 0, 3, 2, 4); _new = object.__new__

def _binary_ops(cls):
    """fast closures for the four operations and the comparisons of one binary format"""
    P, LO, HI, norm, special, wide = cls.p, cls._qmin, cls.emax - cls.p + 1, cls._norm, cls._special, 2*cls.p + 8; python = cls.python; new = _new
    def coerce(y):
        t = type(y)
        if t is int or t is bool or t is _float or t is Fraction or t is Decimal or not isinstance(y, (Number, Complex, str, list, tuple, complex)) and hasattr(y, 'as_integer_ratio'): return cls(y)
        if isinstance(y, Number): raise TypeError('convert formats explicitly')
        return None
    def make(m, e):
        n = m.bit_length() - P
        if n > 0:
            f = e + n
            if LO <= f < HI:
                q = m >> n; r = m - (q << n); h = 1 << (n - 1)
                if r > h or (r == h and q & 1): q += 1
                z = new(cls); z.m = q; z.e = f; return z
            return norm(m, e)
        if LO <= e <= HI and m: z = new(cls); z.m = m; z.e = e; return z
        return norm(m, e)
    def add(x, y):
        if type(y) is not cls:
            y = coerce(y)
            if y is None: return NotImplemented
        a = x.m; b = y.m
        if a and b:
            e = x.e; d = e - y.e
            if d > 0:
                if d > wide: return make((a << (P + 4)) + (1 if b > 0 else -1), e - P - 4)
                a <<= d; e = y.e
            elif d:
                if d < -wide: return make((b << (P + 4)) + (1 if a > 0 else -1), y.e - P - 4)
                b <<= -d
            a += b
            if a: return make(a, e)
            return special(ZERO)
        if a: return x if y.e < 2 else y
        if b: return y if x.e < 2 else x
        u, v = x.e, y.e
        if u < 2: return y if v > 1 or v == 0 else x
        if v < 2 or u == 4: return x
        return y if v == 4 or v == u else special(NAN)
    def neg(y): z = new(cls); m = y.m; z.m = -m; z.e = y.e if m else _NEG[y.e]; return z
    def sub(x, y):
        if type(y) is not cls:
            y = coerce(y)
            if y is None: return NotImplemented
        return add(x, neg(y))
    def mul(x, y):
        if type(y) is not cls:
            y = coerce(y)
            if y is None: return NotImplemented
        a = x.m*y.m
        if a: return make(a, x.e + y.e)
        if not x.isfinite() or not y.isfinite():
            if x.isnan() or y.isnan() or not x or not y: return special(NAN)
            return special(NINF if x.signbit() != y.signbit() else INF)
        return special(NZERO if x.signbit() != y.signbit() else ZERO)
    def div(x, y):
        if type(y) is not cls:
            y = coerce(y)
            if y is None: return NotImplemented
        a = x.m; b = y.m
        if a and b:
            s = (a < 0) != (b < 0); a = abs(a); b = abs(b); k = P + 2 - a.bit_length() + b.bit_length()
            if k > 0: a <<= k
            else: k = 0
            q, r = divmod(a, b); q = q << 1 | (r != 0); return make(-q if s else q, x.e - y.e - k - 1)
        s = x.signbit() != y.signbit()
        if not b and y.e < 2:                                        # division by zero
            if python: raise ZeroDivisionError('float division by zero')
            return special(NAN) if not a and x.e in (0, 1, 4) else special(NINF if s else INF)
        if x.isnan() or y.isnan() or (x.isinf() and y.isinf()): return special(NAN)
        if x.isinf(): return special(NINF if s else INF)
        return special(NZERO if s else ZERO)
    def swap(f):
        def g(x, y):
            y = coerce(y); return NotImplemented if y is None else f(y, x)
        return g
    def order(x, y):
        """-1, 0, 1, or None when one is NaN"""
        a, b = x.m, y.m
        if a and b:
            if (a < 0) != (b < 0): return -1 if a < 0 else 1
            d = x.e - y.e
            if d:
                u, v = a.bit_length() + x.e, b.bit_length() + y.e
                if u != v: return 1 if (u > v) == (a > 0) else -1
                if d > 0: a <<= d
                else: b <<= -d
            return (a > b) - (a < b)
        if x.isnan() or y.isnan(): return None
        k = lambda z: (1 if z.m > 0 else -1) if z.m else (0, 0, 2, -2)[z.e]
        u, v = k(x), k(y); return (u > v) - (u < v)
    def exact(x, y):
        """comparison with a Python number is exact, as for float"""
        if type(y) is int or isinstance(y, (int, _float, Fraction, Decimal)):
            if x.isnan() or y != y: return None
            if not x.isfinite(): return 0 if y == _float(str(x)) else -1 if x.signbit() else 1
            if isinstance(y, (_float, Decimal)) and y in (math.inf, -math.inf): return -1 if y > 0 else 1
            a, b = x.as_integer_ratio(); c, d = y.as_integer_ratio(); u, v = a*d, c*b; return (u > v) - (u < v)
        if isinstance(y, Number): return exact(x, y.fraction() if y.isfinite() else _float(str(y)))
        return NotImplemented
    def compare(good, other=False):
        def f(x, y):
            c = order(x, y) if type(y) is cls else exact(x, y)
            return c if c is NotImplemented else other if c is None else c in good
        return f
    cls.__add__ = cls.__radd__ = add; cls.__sub__ = sub; cls.__rsub__ = swap(sub); cls.__mul__ = cls.__rmul__ = mul; cls.__truediv__ = div; cls.__rtruediv__ = swap(div)
    cls.__lt__, cls.__le__, cls.__gt__, cls.__ge__, cls.__eq__, cls.__ne__ = compare((-1,)), compare((-1, 0)), compare((1,)), compare((0, 1)), compare((0,)), compare((-1, 1), True)
    cls.__hash__ = Number.__hash__

class Decimal_(Number):
    """a value of the module decimal together with the context of the format"""
    __slots__ = ('v', '_raw')
    radix = 10
    def __new__(cls, x=0):
        if type(x) is cls: return x
        c = cls._ctx; r = _new(cls)
        if type(x) is int: r.v = c.create_decimal(x); return r
        x = _from(cls, x); r.v = c.create_decimal(x) if isinstance(x, (str, Decimal)) else c.divide(Decimal(x[0]), Decimal(x[1])); return r
    def as_integer_ratio(self): return self.v.as_integer_ratio()
    def isfinite(self): return self.v.is_finite()
    def isinf(self): return self.v.is_infinite()
    def isnan(self): return self.v.is_nan()
    def signbit(self): return self.v.is_signed()
    def __bool__(self): return bool(self.v) if not self.v.is_nan() else True
    def __neg__(self): r = _new(type(self)); r.v = self.v.copy_negate(); return r
    def __abs__(self): r = _new(type(self)); r.v = self.v.copy_abs(); return r
    def __str__(self):
        v = self.v
        if not self.python: return str(v)
        if not v.is_finite(): return ('-' if v.is_signed() else '')*(not v.is_nan()) + ('nan' if v.is_nan() else 'inf')
        s = '-' if v.is_signed() else ''
        if not v: return s + '0.0'
        d = ''.join(map(str, v.as_tuple().digits)).rstrip('0'); k = v.adjusted()
        if -5 < k < max(16, self.p): return s + (d[:k+1].ljust(k + 1, '0') + '.' + (d[k+1:] or '0') if k >= 0 else '0.' + '0'*(-k - 1) + d)
        return s + d[0] + ('.' + d[1:] if len(d) > 1 else '') + 'e%s%02d' % ('-' if k < 0 else '+', abs(k))
    def to_decimal(self): return self.v
    def _exp10(self): return self.v.adjusted()
    def _mpf(self, p):
        v = self.v
        if not v.is_finite(): return _mp.fnan if v.is_nan() else _mp.fninf if v < 0 else _mp.finf
        return _mp.from_rational(*v.as_integer_ratio(), p, 'n')
    @classmethod
    def _of(cls, v):
        s, m, e, b = v; r = _new(cls)
        if not m: r.v = Decimal({_mp.finf: 'inf', _mp.fninf: '-inf', _mp.fnan: 'nan'}.get(v, '0')); return r
        k = (e + b)*0.30103
        if k > cls.emax + 2: r.v = Decimal('-inf' if s else 'inf'); return r
        if k < cls.emin - 2*cls.p: r.v = cls._ctx.create_decimal(Decimal('-1e-9999999' if s else '1e-9999999')); return r
        m = -int(m) if s else int(m); r.v = cls._ctx.divide(Decimal(m << e), Decimal(1)) if e >= 0 else cls._ctx.divide(Decimal(m), Decimal(1 << -e)); return r
    def bits(self):
        """interchange word: binary integer decimal encoding"""
        try: return self._raw
        except AttributeError: pass
        w, p, v = self.width, self.p, self.v; s = int(v.is_signed()) << (w - 1); _, d, q = v.as_tuple(); c = int(''.join(map(str, d)) or '0')
        if v.is_infinite(): return s | 30 << (w - 6)
        if v.is_nan(): return s | 31 << (w - 6) | int(v.is_snan()) << (w - 7) | c
        q += p - 1 - self.emin; k = _BID[w]
        return s | q << k | c if c < 1 << k else s | 3 << (w - 3) | q << (k - 2) | c & ((1 << (k - 2)) - 1)
    @classmethod
    def from_bits(cls, word):
        """number stored in an interchange word; a coefficient outside the format has the value zero"""
        word = cls._word(word); w, p = cls.width, cls.p; s = '-' if word >> (w - 1) else ''; tag = word >> (w - 6) & 31
        if tag == 30: t = s + 'Infinity'
        elif tag == 31:
            c = word & ((1 << (w - 4 - {32: 8, 64: 10, 128: 14}[w])) - 1); c = 0 if c >= 10**(p - 1) else c
            t = s + ('sNaN' if word >> (w - 7) & 1 else 'NaN') + (str(c) if c else '')
        else:
            k = _BID[w]; h = k - 2 if tag >= 24 else k; q = word >> h & ((1 << (w - k - 1)) - 1); c = word & ((1 << h) - 1) | (1 << k if tag >= 24 else 0)
            t = '%s%de%d' % (s, 0 if c >= 10**p else c, q + cls.emin - p + 1)
        r = _new(cls); r.v = Decimal(t); r._raw = word; return r
_BID = {32: 23, 64: 53, 128: 113}

def _decimal_ops(cls):
    c, new, python = cls._ctx, _new, cls.python
    def coerce(y):
        t = type(y)
        if t is int or t is bool or t is _float or t is Fraction or t is Decimal: return cls(y).v
        if isinstance(y, Number): raise TypeError('convert formats explicitly')
        return None
    def op(f):
        def g(x, y):
            y = y.v if type(y) is cls else coerce(y)
            if y is None: return NotImplemented
            r = new(cls); r.v = f(x.v, y); return r
        def h(x, y):
            y = coerce(y)
            if y is None: return NotImplemented
            r = new(cls); r.v = f(y, x.v); return r
        return g, h
    def divide(a, b, f=c.divide):
        if python and not b: raise ZeroDivisionError('float division by zero')
        return f(a, b)
    cls.__add__, cls.__radd__ = op(c.add); cls.__sub__, cls.__rsub__ = op(c.subtract); cls.__mul__, cls.__rmul__ = op(c.multiply); cls.__truediv__, cls.__rtruediv__ = op(divide)
    q = decimal.Context(prec=60, traps=[])
    def compare(f, other=False):
        def g(x, y):
            y = y.v if type(y) is cls else y
            if isinstance(y, Number): y = y.fraction() if y.isfinite() else _float(str(y))
            if isinstance(y, (Complex, complex)): return NotImplemented
            if x.v.is_nan() or y != y: return other
            if isinstance(y, Fraction): return f(x.fraction() if x.isfinite() else _float(str(x)), y)
            return f(x.v, y) if isinstance(y, (Decimal, int, _float)) else NotImplemented
        return g
    o = operator; cls.__lt__, cls.__le__, cls.__gt__, cls.__ge__, cls.__eq__, cls.__ne__ = (compare(f, f is o.ne) for f in (o.lt, o.le, o.gt, o.ge, o.eq, o.ne)); cls.__hash__ = Number.__hash__

_TABLE = {'binary16': (2, 16, 11, -14, 15), 'binary32': (2, 32, 24, -126, 127), 'binary64': (2, 64, 53, -1022, 1023), 'binary128': (2, 128, 113, -16382, 16383), 'binary256': (2, 256, 237, -262142, 262143),
          'decimal32': (10, 32, 7, -95, 96), 'decimal64': (10, 64, 16, -383, 384), 'decimal128': (10, 128, 34, -6143, 6144)}
def make(name, python=False):
    """class of one format; with python=True errors are raised where Python raises them for float"""
    r, w, p, lo, hi = _TABLE[name]; d = dict(__slots__=(), width=w, p=p, emin=lo, emax=hi, python=python, __module__=__name__)
    d['digits10'], d['max_digits10'] = (p, p) if r == 10 else ((p - 1)*30103//100000, 2 + p*30103//100000)
    if python: d['__repr__'] = lambda x: str(x)
    if r == 2: d.update(_qmin=lo - p + 1, _top=1 << p) ; c = type(name, (Binary,), d); c._top = min(c._top, 1 << (hi - 1)) if hi < p else c._top; _binary_ops(c)
    else: d['_ctx'] = decimal.Context(prec=p, Emin=lo, Emax=hi, clamp=1, rounding=decimal.ROUND_HALF_EVEN, traps=[]); c = type(name, (Decimal_,), d); _decimal_ops(c)
    if r == 2: c.epsilon = c._norm(1, 1 - p); c.smallest = c._norm(1, lo); c.largest = c._norm((1 << p) - 1, hi - p + 1); c.tiny = c._norm(1, lo - p + 1)
    else: c.epsilon, c.smallest, c.largest, c.tiny = c('1e%d' % (1 - p)), c('1e%d' % lo), c('9.%se%d' % ('9'*(p - 1), hi)), c('1e%d' % (lo - p + 1))
    return c
binary16, binary32, binary64, binary128, binary256, decimal32, decimal64, decimal128 = formats = tuple(make(n) for n in _TABLE)

class Matrix:
    """rectangular table of numbers of one format; @ rounds after every operation"""
    def __init__(self, T, rows):
        self.T = T; self.rows = tuple(tuple(T(x) for x in r) for r in rows)
        if not self.rows or not self.rows[0] or any(len(r) != len(self.rows[0]) for r in self.rows): raise ValueError('non-empty rectangular matrix required')
    def __matmul__(self, o):
        if self.T != o.T or len(self.rows[0]) != len(o.rows): raise ValueError('incompatible dimensions or formats')
        c = tuple(zip(*o.rows)); return Matrix(self.T, [[sum((x*y for x, y in zip(r, k)), self.T()) for k in c] for r in self.rows])

# ==================================================================== elementary functions
_F = {k: getattr(_mp, 'mpf_' + k) for k in 'exp log sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh erf erfc gamma'.split()}
def _prec(T, *xs):
    """guard precision in bits; decimal arguments are converted with enough bits to keep their phase"""
    if T.radix == 2: return T.p + 40
    return 4*(T.p*4 + 16) + int(3.33*max([0] + [x.v.adjusted() for x in xs if x.isfinite()]))
def _once(T, f, w):
    """f(precision) gives an mpmath value; evaluated again if the rounding could be doubtful"""
    v = f(w)
    if T.radix == 2 and v[1]:
        n = v[3] - T.p
        if n > 8:
            r = int(v[1]) & ((1 << n) - 1); h = 1 << (n - 1)
            if abs(r - h) <= 1 << max(n - 24, 3) and n < w: v = f(w + T.p + 64)
    return T._of(v)
def _log1p(x, w): e = max(-(x[2] + x[3]), 0); return _mp.mpf_log(_mp.mpf_add(_mp.fone, x, w + 2*e + 8, 'n'), w + e, 'n')
def _expm1(x, w): e = max(-(x[2] + x[3]), 0); return _mp.mpf_sub(_mp.mpf_exp(x, w + e + 8, 'n'), _mp.fone, w, 'n')
def _logb(x, w, b): return _mp.mpf_div(_mp.mpf_log(x, w + 8, 'n'), _mp.mpf_log(_mp.from_int(b), w + 8, 'n'), w, 'n')
def _lgamma(x, w):
    if x[0]:                                                          # reflection keeps the logarithm of the absolute value
        y = _mp.mpf_sin_pi(x, w + 20, 'n'); a = _mp.mpf_abs(_mp.mpf_div(_mp.mpf_pi(w + 20), _mp.mpf_mul(y, _mp.mpf_neg(x), w + 20, 'n'), w + 20, 'n'))
        return _mp.mpf_sub(_mp.mpf_log(a, w + 20, 'n'), _mp.mpf_loggamma(_mp.mpf_neg(x), w + 20, 'n'), w, 'n')
    return _mp.mpf_loggamma(x, w, 'n')
def _guard(f, *a):
    try: return f(*a)
    except _mp.ComplexResult: return _mp.fnan
    except (ValueError, ZeroDivisionError): return _mp.fnan
def sqrt(x):
    if not isinstance(x, Number): return math.sqrt(x)
    T = type(x)
    if not x or x.isnan() or (x.isinf() and not x.signbit()): return x
    if x.signbit(): return T('nan')
    if T.radix == 10: r = _new(T); r.v = T._ctx.sqrt(x.v); return r
    m, e = x.m, x.e; k = max(2*T.p + 4 - m.bit_length(), 0); k += (e - k) & 1; m <<= k; q = math.isqrt(m); return T._norm(q << 1 | (q*q != m), (e - k)//2 - 1)
def _unary(name, special):
    """special: values at infinity, at minus infinity and at zero (None: evaluate or return the argument)"""
    F = _F.get(name) or {'log2': lambda x, w, r: _logb(x, w, 2), 'log10': lambda x, w, r: _logb(x, w, 10), 'log1p': lambda x, w, r: _log1p(x, w), 'expm1': lambda x, w, r: _expm1(x, w), 'lgamma': lambda x, w, r: _lgamma(x, w)}[name]
    native = getattr(math, name); odd = {'sin': 0, 'tan': 1, 'asin': 1, 'atan': 0, 'sinh': 1, 'tanh': 0, 'asinh': 0, 'atanh': 1}.get(name)
    def f(x):
        if not isinstance(x, Number): return native(x)
        T = type(x)
        if x.isnan(): return x
        if x.isinf():
            v = special[x.signbit()]; return T('nan') if v is None else v(T) if callable(v) else x if v == 'x' else T(v)
        if not x and special[2] is not None: v = special[2]; return x if v == 'x' else T('-inf' if x.signbit() else 'inf') if v == 'pole' else T(v)
        if name in ('exp', 'expm1', 'sinh', 'cosh') and abs(x) > 1 and abs(x) > (T.emax + T.p + 4)*(1 if T.radix == 2 else 3):   # far beyond the range
            if not x.signbit() or name == 'cosh': return T('inf')
            return T(0) if name == 'exp' else T(-1) if name == 'expm1' else T('-inf')
        if odd is not None and T.radix == 2 and x.m.bit_length() + x.e < -(T.p + 8)//2 - 2 - T.p//2: return T._norm((x.m << (T.p + 8)) + (1 if odd == (x.m > 0) else -1), x.e - T.p - 8)
        if name in ('expm1', 'log1p') and T.radix == 2 and x.m.bit_length() + x.e < -T.p - 8: return T._norm((x.m << (T.p + 8)) + (1 if name == 'expm1' else -1), x.e - T.p - 8)
        if T.radix == 10 and x.v.adjusted() < -2*T.p and (odd is not None or name in ('expm1', 'log1p')): return x
        if name in ('erf', 'erfc', 'gamma', 'tanh') and abs(x) > T.emax:
            if name == 'gamma': return T('nan') if x.signbit() and x.is_integer() else T('inf') if not x.signbit() else T(0)*(1 if int(x) & 1 else -1)
            return T(-1 if x.signbit() else 1) if name != 'erfc' else T(2 if x.signbit() else 0)
        if name == 'gamma' and x.signbit() and x.is_integer(): return T('nan')
        if name == 'lgamma' and (x.signbit() or not x) and x.is_integer(): return T('inf')
        if name in ('atanh',) and abs(x) == 1: return T('-inf' if x.signbit() else 'inf')
        if name == 'log1p' and x == -1: return T('-inf')
        w = _prec(T, x); r = _once(T, lambda w: _guard(F, x._mpf(w), w, 'n'), w)
        return copysign(r, x) if not r and odd is not None else r
    f.__name__ = name; f.__doc__ = 'Evaluate %s in the format of the argument (angles in radians).' % name; return f
_half = lambda T: T._of(_mp.mpf_shift(_mp.mpf_pi(T.p*4 + 60), -1)); _mhalf = lambda T: -_half(T)
for _n, _s in dict(exp=('inf', 0, 1), expm1=('inf', -1, 'x'), log=('inf', None, '-inf'), log1p=('inf', None, 'x'), log2=('inf', None, '-inf'), log10=('inf', None, '-inf'), sin=(None, None, 'x'), cos=(None, None, 1), tan=(None, None, 'x'), asin=(None, None, 'x'), acos=(None, None, None),
                   atan=(_half, _mhalf, 'x'), sinh=('x', 'x', 'x'), cosh=('inf', 'inf', 1), tanh=(1, -1, 'x'), asinh=('x', 'x', 'x'), acosh=('inf', None, None), atanh=(None, None, 'x'), erf=(1, -1, 'x'), erfc=(0, 2, 1), gamma=('inf', None, 'pole'), lgamma=('inf', 'inf', 'inf')).items(): globals()[_n] = _unary(_n, _s)
_ln = log
def log(x, base=None):
    """Natural logarithm, or logarithm to any base."""
    if base is None: return _ln(x)
    if not isinstance(x, Number): return math.log(x, base)
    T = type(x); b = x._cast(base)
    if x.isfinite() and b.isfinite() and x > 0 and b > 0 and b != 1: return _once(T, lambda w: _mp.mpf_div(_mp.mpf_log(x._mpf(w), w + 8, 'n'), _mp.mpf_log(b._mpf(w), w + 8, 'n'), w, 'n'), _prec(T, x, b))
    u, v = _ln(x), _ln(b); return T('nan') if u.isnan() or v.isnan() or (not u and not v) else copysign(T('inf'), u)*copysign(T(1), v) if not v else u/v
def cbrt(x):
    """Cube root."""
    if not isinstance(x, Number): return math.cbrt(x)
    if not x or not x.isfinite(): return x
    T = type(x); r = _once(T, lambda w: _mp.mpf_nthroot(abs(x)._mpf(w), 3, w, 'n'), _prec(T)); return copysign(r, x)
def exp2(x): return type(x)(2)**x if isinstance(x, Number) else math.exp2(x)
def atan2(y, x):
    """Angle of the point (x, y), between -pi and pi."""
    if not isinstance(y, Number) and not isinstance(x, Number): return math.atan2(y, x)
    if not isinstance(y, Number): y = x._cast(y)
    x = y._cast(x); T = type(y)
    if x.isnan() or y.isnan(): return T('nan')
    pi_ = lambda k: copysign(T._of(_mp.mpf_div(_mp.mpf_mul_int(_mp.mpf_pi(T.p*4 + 60), k, T.p*4 + 60, 'n'), _mp.from_int(4), T.p*4 + 60, 'n')), y)
    if not y: return pi_(4) if x.signbit() else y
    if not x or (y.isinf() and not x.isinf()): return pi_(2)
    if x.isinf(): return (pi_(3) if x.signbit() else pi_(1)) if y.isinf() else pi_(4) if x.signbit() else copysign(T(0), y)
    return _once(T, lambda w: _mp.mpf_atan2(y._mpf(w), x._mpf(w), w, 'n'), _prec(T))
def _power(x, y):
    T = type(x); one = T(1)
    if not y or x == 1: return one
    if x.isnan() or y.isnan(): return T('nan')
    whole = y.is_integer() if y.isfinite() else True; odd = whole and y.isfinite() and int(y) & 1; neg = y.signbit()
    if not x:
        if neg:
            if T.python: raise ZeroDivisionError('0.0 cannot be raised to a negative power')
            return T('-inf') if odd and x.signbit() else T('inf')
        return x if odd else T(0)
    if y.isinf(): a = abs(x); return one if a == 1 else T('inf') if (a > 1) != neg else T(0)
    if x.isinf(): return (T(0) if neg else T('inf'))*(-1 if odd and x.signbit() else 1)
    if x.signbit() and not whole:
        if T.python: return complex_type(T)(x)**complex_type(T)(y)
        return T('nan')
    if y == T('0.5'): return sqrt(x)
    n = int(y) if whole else None
    if n is not None and 0 < n <= 64:
        a, b = x.as_integer_ratio()
        if max(a.bit_length(), b.bit_length())*n < 40000: r = T((Fraction(a, b))**n if b > 1 else a**n); return _over(T, r)
    s = odd and x.signbit(); a = abs(x)
    if a == 1: return -one if s else one
    L = _mp.to_float(_mp.mpf_mul(_mp.mpf_log(a._mpf(80), 60, 'n'), y._mpf(80), 60, 'n'), strict=False)/(0.6931471805599453 if T.radix == 2 else 2.302585092994046)
    if L > T.emax + 2: r = T('inf')
    elif L < T.emin - T.p - 3: r = T(0)
    else:
        w = _prec(T) + 24 + max(int(abs(L)).bit_length(), 0); exact = False
        if n is not None: r = _once(T, lambda w: _mp.mpf_pow_int(a._mpf(w), n, w + abs(n).bit_length() + 8, 'n'), w)
        else: r = _once(T, lambda w: _mp.mpf_pow(a._mpf(w), y._mpf(w), w, 'n'), w)
    return _over(T, -r if s else r)
def _over(T, r):
    if T.python and r.isinf(): raise OverflowError('(34, \'Numerical result out of range\')')
    return r
def degrees(x): return _once(type(x), lambda w: _mp.mpf_div(_mp.mpf_mul_int(x._mpf(w), 180, w + 8, 'n'), _mp.mpf_pi(w + 8), w, 'n'), _prec(type(x))) if isinstance(x, Number) and x.isfinite() and x else x if isinstance(x, Number) else math.degrees(x)
def radians(x): return _once(type(x), lambda w: _mp.mpf_div(_mp.mpf_mul(x._mpf(w), _mp.mpf_pi(w + 8), w + 8, 'n'), _mp.from_int(180), w, 'n'), _prec(type(x))) if isinstance(x, Number) and x.isfinite() and x else x if isinstance(x, Number) else math.radians(x)
def _rem(x, y, near):
    if not isinstance(x, Number) and isinstance(y, Number): x = y._cast(x)
    if not isinstance(x, Number): return (math.remainder if near else math.fmod)(x, y)
    y = x._cast(y); T = type(x)
    if not y or x.isinf() or x.isnan() or y.isnan(): return T('nan')
    if y.isinf() or not x: return x
    if T.radix == 2 and not near:                                       # integers only: no greatest common divisor
        e = min(x.e, y.e); d = x.e - y.e; b = abs(y.m)
        a = abs(x.m)*_builtin_pow(2, d, b) % b if d > 0 else abs(x.m) % (b << -d); return copysign(T._norm(a, e), x)
    a, b = x.fraction(), y.fraction(); q = round(a/b) if near else int(a/b); r = T(a - q*b); return r if r else copysign(r, x)
def fmod(x, y): return _rem(x, y, False)
def remainder(x, y): return _rem(x, y, True)
def isfinite(x): return x.isfinite() if isinstance(x, Number) else math.isfinite(x)
def isinf(x): return x.isinf() if isinstance(x, Number) else math.isinf(x)
def isnan(x): return x.isnan() if isinstance(x, Number) else math.isnan(x)
def fabs(x): return abs(x)
def copysign(x, y):
    if not isinstance(x, Number): return math.copysign(x, y)
    return -x if x.signbit() != (y.signbit() if isinstance(y, Number) else math.copysign(1, y) < 0) else x
def ldexp(x, n):
    if not isinstance(x, Number): return math.ldexp(x, n)
    n = operator.index(n)
    if not x or not x.isfinite(): return x
    if x.radix == 2: return x._norm(x.m, x.e + n)
    return type(x)._of(_mp.mpf_shift(x._mpf(_prec(type(x))), n)) if abs(n) > 1000 else type(x)(x.fraction()*Fraction(2)**n)
def pow(x, y, mod=None): return x**y if mod is None else _builtin_pow(x, y, mod)
from math import ceil, floor, trunc, factorial, comb, perm, gcd, lcm, prod, inf, nan, pi, e, tau
_CONST = {'pi': lambda w: _mp.mpf_pi(w), 'e': lambda w: _mp.mpf_e(w), 'tau': lambda w: _mp.mpf_shift(_mp.mpf_pi(w), 1), 'ln2': lambda w: _mp.mpf_ln2(w), 'ln10': lambda w: _mp.mpf_ln10(w), 'sqrt2': lambda w: _mp.mpf_sqrt(_mp.from_int(2), w), 'sqrt3': lambda w: _mp.mpf_sqrt(_mp.from_int(3), w),
          'phi': lambda w: _mp.mpf_phi(w), 'egamma': lambda w: _mp.mpf_euler(w), 'inf': lambda w: _mp.finf, 'nan': lambda w: _mp.fnan}
def constant(T, name): 
    """pi, e, tau, ln2, ln10, sqrt2, sqrt3, phi, egamma, inf or nan, rounded once to the format T"""
    return T._of(_CONST[name](1100))
def modf(x):
    """fractional and integral parts, both with the sign of x"""
    if not isinstance(x, Number): return math.modf(x)
    if not isfinite(x): return (x if isnan(x) else copysign(type(x)(), x)), x
    n = type(x)(int(x)); return copysign(x - n, x), copysign(n, x)
def frexp(x):
    """m and n with x = m*2**n and 0.5 <= abs(m) < 1"""
    if not isinstance(x, Number): return math.frexp(x)
    if not x or not isfinite(x): return x, 0
    if x.radix == 2: n = x.m.bit_length() + x.e; r = _new(type(x)); r.m = x.m; r.e = x.e - n; return r, n
    a, b = abs(x).as_integer_ratio(); k = a.bit_length() - b.bit_length(); n = k + (a >= b << k if k >= 0 else a << -k >= b); return ldexp(x, -n), n
def fsum(xs):
    """sum of the exact values, rounded once"""
    xs = list(xs); T = next((type(v) for v in xs if isinstance(v, Number)), None)
    if T is None: return math.fsum(xs)
    v = [T(x) for x in xs]
    if not all(map(isfinite, v)): return sum(v, T())
    if T.radix == 2 and v:
        k = [x for x in v if x.m]
        if not k: return T()
        e = min(x.e for x in k); return T._norm(sum(x.m << (x.e - e) for x in k), e)
    return T(sum((x.fraction() for x in v), Fraction()))
def hypot(*xs):
    """square root of the sum of the squares, rounded once"""
    T = next((type(v) for v in xs if isinstance(v, Number)), None)
    if T is None: return math.hypot(*xs)
    v = [T(x) for x in xs]
    if any(map(isinf, v)): return T('inf')
    if any(map(isnan, v)): return T('nan')
    def f(w):
        s = _mp.fzero
        for x in v: a = x._mpf(w); s = _mp.mpf_add(s, _mp.mpf_mul(a, a), 2*w, 'n')
        return _mp.mpf_sqrt(s, w, 'n')
    return _once(T, f, _prec(T) + T.p)
def dist(a, b): return hypot(*(x - y for x, y in zip(a, b, strict=True)))
def ulp(x):
    if not isinstance(x, Number): return math.ulp(x)
    T = type(x); x = abs(x)
    if not x.isfinite(): return x
    if T.radix == 2: return T._norm(1, max(x.m.bit_length() + x.e - T.p, T._qmin)) if x else T.tiny
    return T('1e%d' % max(x.v.adjusted() - T.p + 1, T.emin - T.p + 1)) if x else T.tiny
def nextafter(x, y):
    """next number of the format after x in the direction of y"""
    if not isinstance(x, Number): return math.nextafter(x, y)
    T = type(x); y = x._cast(y)
    if x.isnan() or y.isnan(): return T('nan')
    if x == y: return y
    up = y > x
    if T.radix == 10: r = _new(T); r.v = T._ctx.next_plus(x.v) if up else T._ctx.next_minus(x.v); return r
    if not x: return T.tiny if up else -T.tiny
    b = abs(x).bits(); b += 1 if up == (not x.signbit()) else -1; r = T.from_bits(b); del r._raw; return -r if x.signbit() else r
def fma(x, y, z):
    """x*y + z, rounded once"""
    T = next((type(v) for v in (x, y, z) if isinstance(v, Number)), None)
    if T is None: return math.fma(x, y, z)
    x, y, z = T(x), T(y), T(z)
    if not (x.isfinite() and y.isfinite() and z.isfinite()): return x*y + z
    r = x.fraction()*y.fraction() + z.fraction(); return T(r) if r else x*y + z
def isclose(a, b, *, rel_tol=1e-9, abs_tol=0):
    """comparison of the exact values with a relative and an absolute tolerance"""
    if min(rel_tol, abs_tol) < 0: raise ValueError('negative tolerance')
    if a == b: return True
    if not isfinite(a) or not isfinite(b): return False
    x, y, r, s = (Fraction(*map(int, v.as_integer_ratio())) for v in (a, b, rel_tol, abs_tol)); return abs(x - y) <= max(s, r*max(abs(x), abs(y)))
# ==================================================================== statistics
def describe(xs):
    """exact summaries of the stored sample, rounded once"""
    xs = list(xs); T = type(xs[0]); q = [x.fraction() for x in xs]
    return {k: T(getattr(statistics, k)(q)) for k in ('mean', 'median', 'mode', 'variance')} | {'stdev': stdev(xs)}
def regression(xs, ys):
    """slope and intercept of the least-squares line"""
    x, y = list(xs), list(ys)
    if len(x) != len(y) or len(x) < 2: raise ValueError('paired data required')
    T = type(x[0]); u, v = [t.fraction() for t in x], [t.fraction() for t in y]; a, b = statistics.mean(u), statistics.mean(v)
    m = sum((i - a)*(j - b) for i, j in zip(u, v))/sum((i - a)**2 for i in u); return T(m), T(b - m*a)
def _stat(xs, op):
    xs = list(xs)
    if not xs: raise statistics.StatisticsError('empty sample')
    return type(xs[0])(op([xs[0]._cast(x).fraction() for x in xs]))
def mean(xs): return _stat(xs, statistics.mean)
def median(xs): return _stat(xs, statistics.median)
def mode(xs): return _stat(xs, statistics.mode)
def variance(xs): return _stat(xs, statistics.variance)
def stdev(xs):
    """sample standard deviation, rounded once"""
    xs = list(xs); T = type(xs[0]); q = statistics.variance([xs[0]._cast(x).fraction() for x in xs])
    return _once(T, lambda w: _mp.mpf_sqrt(_mp.from_rational(q.numerator, q.denominator, w, 'n'), w, 'n'), 640)
def sample(T, n, seed=0, distribution='random', *args):
    """random numbers: integer bits of the generator of Python, transformed with 512 bits and rounded once"""
    from mpmath import MPContext
    g = MPContext(); g.prec = 512; rng = random.Random(seed); conv = lambda x: g.make_mpf(T(x)._mpf(2000))
    u = lambda: g.ldexp(2*rng.getrandbits(511) + 1, -512)
    def normal(): a = g.sqrt(-2*g.log(u())); return a*g.cos(2*g.pi*u())
    def gamma_sample(s):
        if s < 1: a = gamma_sample(s + 1); return a*u()**(1/s)
        d = s - g.mpf(1)/3; c = 1/g.sqrt(9*d)
        while True:
            z = normal()
            if 1 + c*z <= 0: continue
            v = (1 + c*z)**3
            if g.log(u()) < z*z/2 + d*(1 - v + g.log(v)): return d*v
    if not all(T(x).isfinite() for x in args): raise ValueError('finite parameters required')
    P = [conv(x) for x in args]
    def draw():
        if distribution == 'random' and not P: return u()
        if distribution == 'uniform': a, b = P; return a + (b - a)*u()
        if distribution in ('gauss', 'normalvariate'): m, s = P or (0, 1); return m + s*normal()
        if distribution == 'expovariate':
            r, = P or (g.mpf(1),)
            if not r: raise ValueError('zero rate')
            return -g.log(u())/r
        if distribution == 'betavariate':
            a, b = P
            if min(a, b) <= 0: raise ValueError('positive shape required')
            x, y = gamma_sample(a), gamma_sample(b); return x/(x + y)
        if distribution == 'triangular':
            a, b, *m = P or (g.mpf(0), g.mpf(1)); c = m[0] if m else (a + b)/2
            if not a <= c <= b or len(m) > 1: raise ValueError('invalid triangular parameters')
            if a == b: return a
            v = u(); return a + g.sqrt(v*(b - a)*(c - a)) if v < (c - a)/(b - a) else b - g.sqrt((1 - v)*(b - a)*(b - c))
        raise ValueError('unsupported distribution or parameters')
    out = []
    for _ in range(n):
        x = T._of(draw()._mpf_)
        out.append(T(1) - T(T.radix)**-T.p if distribution == 'random' and x == 1 else x)
    return out
# ==================================================================== complex numbers
class Complex:
    """pair of numbers of one format: Complex(binary128, '1', '2').  The four operations round each component
    after every step, as Python does for complex; the functions use guard digits."""
    __slots__ = ('real', 'imag')
    T = None
    def __new__(cls, *a):
        if cls.T is None: cls = complex_type(a[0]); a = a[1:]
        re, im = (tuple(a) + (0, 0))[:2] if len(a) != 1 else (a[0], None); T = cls.T
        if isinstance(re, str):
            if im is not None and im != 0: return _cnew(cls, T(re), T(im))
            return cls._parse(re)
        if im is None:
            if type(re) is cls: return re
            if isinstance(re, (complex, Complex)): return _cnew(cls, T(re.real), T(re.imag))
            return _cnew(cls, T(re), T(0))
        if isinstance(re, (complex, Complex)) or isinstance(im, (complex, Complex)):
            r, i = T(re.real), T(re.imag); return _cnew(cls, r - T(im.imag), i + T(im.real))
        return _cnew(cls, T(re), T(im))
    @classmethod
    def _parse(cls, s):
        import re
        t = s.strip().strip('()').replace(' ', '').lower(); n = r'(?:\d+\.?\d*(?:e[+-]?\d+)?|\.\d+(?:e[+-]?\d+)?|inf(?:inity)?|nan)'
        m = re.fullmatch(r'(?:([+-]?%s)(?=[+-]|$))?(?:([+-]?%s?)[ij])?' % (n, n), t)
        if not t or not m: raise ValueError('complex() arg is a malformed string')
        b = m.group(2); return _cnew(cls, cls.T(m.group(1) or 0), cls.T(0 if b is None else b + '1' if b in ('', '+', '-') else b))
    def __repr__(self): return "Complex(%s, '%s', '%s')" % (self.T.__name__, self.real, self.imag) if not self.T.python else str(self)
    def __str__(self): return '(%s%s%sj)' % (self.real, '' if str(self.imag)[0] == '-' else '+', self.imag)
    def __complex__(self): return complex(_float(self.real), _float(self.imag))
    def __bool__(self): return bool(self.real) or bool(self.imag)
    def __hash__(self): return hash(self.real) if not self.imag else hash((self.real, self.imag))
    def _cast(self, v):
        if type(v) is type(self): return v
        if isinstance(v, Complex): raise TypeError('convert components explicitly')
        return type(self)(v)
    def __eq__(self, v):
        if not isinstance(v, (Complex, Number, int, _float, complex, Fraction, Decimal)): return NotImplemented
        return self.real == v.real and self.imag == v.imag
    def __pos__(self): return self
    def __neg__(self): return _cnew(type(self), -self.real, -self.imag)
    def __abs__(self): return hypot(self.real, self.imag)
    def conjugate(self): return _cnew(type(self), self.real, -self.imag)
    def _mpc(self, w): return self.real._mpf(w), self.imag._mpf(w)
def _cnew(cls, a, b): r = _new(cls); r.real = a; r.imag = b; return r
def _cop(f):
    def g(x, y):
        if type(y) is not type(x):
            if not isinstance(y, (Complex, Number, int, _float, complex, Fraction, Decimal)): return NotImplemented
            y = x._cast(y)
        return _cnew(type(x), *f(x.real, x.imag, y.real, y.imag))
    def h(x, y):
        if not isinstance(y, (Number, int, _float, complex, Fraction, Decimal)): return NotImplemented
        y = x._cast(y); return _cnew(type(x), *f(y.real, y.imag, x.real, x.imag))
    return g, h
def _cquot(a, b, c, d):
    if not c and not d:
        if a.python: raise ZeroDivisionError('division by zero')
        return a/c, b/c
    if abs(c) >= abs(d): r = d/c; k = c + d*r; return (a + b*r)/k, (b - a*r)/k
    r = c/d; k = c*r + d; return (a*r + b)/k, (b*r - a)/k
Complex.__add__, Complex.__radd__ = _cop(lambda a, b, c, d: (a + c, b + d)); Complex.__sub__, Complex.__rsub__ = _cop(lambda a, b, c, d: (a - c, b - d))
Complex.__mul__, Complex.__rmul__ = _cop(lambda a, b, c, d: (a*c - b*d, a*d + b*c)); Complex.__truediv__, Complex.__rtruediv__ = _cop(_cquot)
def _cpow(a, b, c, d):
    C = complex_type(type(a)); x = _cnew(C, a, b); T = type(a); one, z = T(1), T(0)
    if not c and not d: return one, z
    if not a and not b:
        if c > 0 and not d: return z, z
        if T.python: raise ZeroDivisionError('0.0 to a negative or complex power')
        return T('nan'), T('nan')
    if not d and c.is_integer() and abs(c) <= 100:
        n = abs(int(c)); r = None; q = x
        while n:
            if n & 1: r = q if r is None else r*q
            n >>= 1
            if n: q = q*q
        r = r if c > 0 else C(1)/r; return r.real, r.imag
    y = _cnew(C, c, d); w = _prec(T) + 40; r = _mp.mpc_pow(x._mpc(w), y._mpc(w), w, 'n'); return T._of(r[0]), T._of(r[1])
Complex.__pow__, Complex.__rpow__ = _cop(_cpow)
_ctypes = {}
def complex_type(T):
    """class of the complex numbers of a format"""
    if T not in _ctypes: _ctypes[T] = type('Complex_' + T.__name__, (Complex,), {'__slots__': (), 'T': T})
    return _ctypes[T]
class _ComplexMath:
    """functions of the module cmath for Complex, and for the numbers of Python"""
    pi, e, tau, inf, nan = math.pi, math.e, math.tau, math.inf, math.nan
    NAMES = 'exp sqrt log log10 sin cos tan asin acos atan sinh cosh tanh asinh acosh atanh'.split()
    def __getattr__(self, name):
        native = getattr(_native_cmath, name)
        if name not in self.NAMES: return native
        F = getattr(_mp, 'mpc_log' if name == 'log10' else 'mpc_' + name)
        def f(z, base=None):
            if isinstance(z, Number): z = Complex(type(z), z)
            if not isinstance(z, Complex): return native(z) if base is None else native(z, base)
            C = type(z); T = z.T
            if name == 'log' and base is not None: return f(z)/f(z._cast(base))
            if not (z.real.isfinite() and z.imag.isfinite()):
                if z.real.isnan() or z.imag.isnan(): return Complex(T, 'nan', 'nan')
                if name == 'log': return Complex(T, T('inf'), atan2(z.imag, z.real))
                if name == 'log10': return Complex(T, T('inf'), atan2(z.imag, z.real)/constant(T, 'ln10'))
                r = native(complex(z)); return Complex(T, T(r.real), T(r.imag))
            if not z:
                if name in ('log', 'log10'):
                    if T.python: raise ValueError('math domain error')
                    return Complex(T, '-inf', z.imag)
                if name in ('sqrt', 'sin', 'tan', 'asin', 'atan', 'sinh', 'tanh', 'asinh', 'atanh'): return z
            if name in ('exp', 'sinh', 'cosh') and abs(z.real) > (T.emax + T.p + 4)*(1 if T.radix == 2 else 3) or name in ('sin', 'cos') and abs(z.imag) > (T.emax + T.p + 4)*(1 if T.radix == 2 else 3):
                if name == 'exp' and z.real < 0: return Complex(T, 0, 0)
                if T.python: raise OverflowError('math range error')
                return Complex(T, 'nan', 'nan')
            if name in ('atan', 'atanh') and ((z.imag if name == 'atan' else z.real) in (1, -1)) and not (z.real if name == 'atan' else z.imag):
                if T.python: raise ValueError('math domain error')
                return Complex(T, 'nan', 'nan')
            low = z.imag.signbit(); q = z.conjugate() if low else z; w = _prec(T, z.real, z.imag) + 40          # value above the cut, then symmetry
            a, b = F(q._mpc(w), w, 'n')
            if name == 'log10': k = _mp.mpf_ln10(w); a, b = _mp.mpf_div(a, k, w, 'n'), _mp.mpf_div(b, k, w, 'n')
            a, b = T._of(a), T._of(b)
            if not q.imag:                                                                                             # the side of the cut follows the sign of zero
                if name in ('asin', 'asinh', 'atan', 'atanh'): b = abs(b)
                elif name == 'acos': b = -abs(b)
            if name in ('sin', 'tan', 'asin', 'atan', 'sinh', 'tanh', 'asinh', 'atanh') and not q.real: a = copysign(a, q.real) if not a or name[0] == 'a' else a
            r = Complex(T, a, -b if low else b)
            if T.python and (r.real.isinf() or r.imag.isinf()): raise OverflowError('math range error')
            return r
        f.__name__ = name; setattr(self, name, f); return f
    def phase(self, z): return atan2(z.imag, z.real) if isinstance(z, (Complex, Number)) else _native_cmath.phase(z)
    def polar(self, z): return (abs(z), self.phase(z)) if isinstance(z, (Complex, Number)) else _native_cmath.polar(z)
    def rect(self, r, a):
        if not isinstance(r, Number): return _native_cmath.rect(r, a)
        T = type(r); a = r._cast(a); w = _prec(T, r, a)
        if not r.isfinite() or not a.isfinite(): return Complex(T, r*cos(a), r*sin(a))
        c, s = _mp.mpf_cos_sin(a._mpf(w), w, 'n'); q = r._mpf(w); return Complex(T, T._of(_mp.mpf_mul(q, c)), T._of(_mp.mpf_mul(q, s)))
    def isfinite(self, z): return isfinite(z.real) and isfinite(z.imag)
    def isinf(self, z): return isinf(z.real) or isinf(z.imag)
    def isnan(self, z): return isnan(z.real) or isnan(z.imag)
    def isclose(self, a, b, *, rel_tol=1e-9, abs_tol=0):
        if not isinstance(a, (Complex, Number)): return _native_cmath.isclose(a, b, rel_tol=rel_tol, abs_tol=abs_tol)
        if min(rel_tol, abs_tol) < 0: raise ValueError('negative tolerance')
        if a == b: return True
        if not self.isfinite(a) or not self.isfinite(b): return False
        r, s = (Fraction(*v.as_integer_ratio()) for v in (rel_tol, abs_tol)); return abs(a - b).fraction() <= max(max(abs(a), abs(b)).fraction()*r, s)
cmath = _ComplexMath()
