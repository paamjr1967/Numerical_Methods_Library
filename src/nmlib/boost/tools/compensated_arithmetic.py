"""compensated_arithmetic

(C) Copyright Nick Thompson 2026.

Translated from boost/math/tools/compensated_arithmetic.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_result = None
def result():
    global _result
    if _result is None:
        def f1():
            volatile_one = 1
            one = float(volatile_one)
            eps = 2.220446049250313e-16
            x = one + eps
            eps_squared = [0.0]
            return evaluate(x, x, -(one + 2.0 * eps), (eps_squared, 0), 0) and eps_squared[0] != 0.0
        _result = f1()
    return _result
def evaluate(a, b, c, result, _a):
    result[0][result[1]] = _fma(a, b, c)
    return True
class two_product():
    def __init__(self):
        self.fused = False
        self.splitter = 0.0
    def init(self):
        self.fused = two_product_is_fused()
        self.splitter = 0.0
        if not self.fused:
            self.splitter = _ldexp(1.0, 27) + 1.0
        return self
    def __call__(self, a, b, p, e):
        if self.fused:
            evaluate(a, b, 0.0, p, 0)
        else:
            p[0][p[1]] = a * b
        e[0][e[1]] = self.error(a, b, p[0][p[1]])
    def error(self, a, b, ab):
        if self.fused:
            e = [0.0]
            evaluate(a, b, -ab, (e, 0), 0)
            return e[0]
        ah = [0.0]
        al = [0.0]
        bh = [0.0]
        bl = [0.0]
        self.split(a, (ah, 0), (al, 0))
        self.split(b, (bh, 0), (bl, 0))
        return ah[0] * bh[0] - ab + ah[0] * bl[0] + al[0] * bh[0] + al[0] * bl[0]
    def split(self, t, hi, lo):
        g = self.splitter * t
        d = g - t
        hi[0][hi[1]] = g - d
        lo[0][lo[1]] = t - hi[0][hi[1]]
def two_product_is_fused():
    return result()
def two_sum_error(a, b, s):
    bb = s - a
    aa = s - bb
    da = a - aa
    db = b - bb
    return da + db
class double_word():
    def __init__(self):
        self.hi = 0.0
        self.lo = 0.0
class double_word_arithmetic():
    def __init__(self):
        self.product = two_product()
    def init(self):
        self.product = two_product().init()
        return self
    def multiply(self, a, b):
        p = [0.0]
        e = [0.0]
        self.product(a.hi, b.hi, (p, 0), (e, 0))
        return double_word_arithmetic_fast_two_sum(p[0], e[0] + (a.hi * b.lo + a.lo * b.hi))
    def multiply_2(self, a, b):
        p = [0.0]
        e = [0.0]
        self.product(a.hi, b, (p, 0), (e, 0))
        return double_word_arithmetic_fast_two_sum(p[0], e[0] + a.lo * b)
    def divide(self, a, b):
        q = _div(a.hi, b)
        p = [0.0]
        e = [0.0]
        self.product(q, b, (p, 0), (e, 0))
        return double_word_arithmetic_fast_two_sum(q, _div(a.hi - p[0] - e[0] + a.lo, b))
    def divide_2(self, a, b):
        q = _div(a.hi, b.hi)
        r = double_word_arithmetic_add(a, double_word_arithmetic_negate(self.multiply_2(b, q)))
        return double_word_arithmetic_fast_two_sum(q, _div(r.hi, b.hi))
def double_word_arithmetic_fast_two_sum(a, b):
    s = a + b
    d = s - a
    return _agg(double_word(), ('hi', 'lo'), (s, b - d,))
def double_word_arithmetic_two_sum(a, b):
    s = a + b
    return _agg(double_word(), ('hi', 'lo'), (s, two_sum_error(a, b, s),))
def double_word_arithmetic_negate(a):
    return _agg(double_word(), ('hi', 'lo'), (-a.hi, -a.lo,))
def double_word_arithmetic_add(a, b):
    s = double_word_arithmetic_two_sum(a.hi, b.hi)
    return double_word_arithmetic_fast_two_sum(s.hi, s.lo + (a.lo + b.lo))
def double_word_arithmetic_add_2(a, b):
    s = double_word_arithmetic_two_sum(a.hi, b)
    return double_word_arithmetic_fast_two_sum(s.hi, s.lo + a.lo)
class compensated_sum():
    def __init__(self, s0):
        self.sum = s0
        self.comp = 0.0
    def add(self, x):
        t = self.sum + x
        self.comp += self.sum - t + x if abs(self.sum) >= abs(x) else x - t + self.sum
        self.sum = t
    def value(self):
        return self.sum + self.comp
