"""Functions written by hand for the translated Boost.Math library.  Part of Numerical_Methods_Library.  MIT License."""
import math, struct
from ._rt import *
from ._rt import _domain_error
def _bits(x): return struct.unpack('<Q', struct.pack('<d', x))[0]
def _own_float_distance_by_bits(a, b, r):
    s = 1 << 63; f = lambda v: s - (v & (s - 1)) if v & s else s + v
    r[0][r[1]] = float(f(_bits(b)) - f(_bits(a))); return True
def _own_has_denorm_now(): return True
LIMIT = 100000000
def _sieve(n):
    """odd numbers below n: byte i stands for 2 i + 1"""
    if n > LIMIT: raise _domain_error('The limit must not exceed %d' % LIMIT)
    m = n//2; b = bytearray([1])*m
    if m: b[0] = 0
    for i in range(1, (math.isqrt(max(n - 1, 1)) + 1)//2 + 1):
        if i < m and b[i]: p = 2*i + 1; k = 2*i*(i + 1); b[k::p] = bytes(len(range(k, m, p)))
    return b
def _own_prime_count(a, b=None, *o):
    if b is None or not isinstance(b, int): return (_sieve(a).count(1) + 1) if a > 2 else 0
    return len(_primes(a, b))
def _primes(a, b): s = _sieve(b); return ([2] if a <= 2 < b else []) + [2*i + 1 for i in range(max(a//2, 1), len(s)) if s[i]]
def _own_prime_sieve(n, out, *o): out.extend(_primes(0, n))
def _own_prime_range(a, b, out, *o): out.extend(_primes(a, b))
def _own_one(*a): return 1
def _own_nothing(*a): return None
_g = globals()
for _k in 'isnan isinf isfinite isnormal fpclassify signbit copysign changesign sign fabs sqrt floor ceil ldexp frexp fmod trunc round hypot fma ilogb logb scalbn modf fdim fmax fmin'.split(): _g['_' + _k] = _g['_' + _k]
