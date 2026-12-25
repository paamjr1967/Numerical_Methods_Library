"""polynomial

(C) Copyright John Maddock 2006.
(C) Copyright Jeremy William Murphy 2015.

Translated from boost/math/tools/polynomial.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def division_impl(q, u, v, n, k):
    _wr(q.op_item(k), _div((_t1 := u.op_item(n + k))[0][_t1[1]], v.op_item_2(n)))
    j = n + k
    while j > k:
        j = (j - 1) & 0xffffffffffffffff
        (_t4 := u.op_item(j))[0][_t4[1]] -= (_t3 := q.op_item(k))[0][_t3[1]] * v.op_item_2((j - k) & 0xffffffffffffffff)
def division(u, v):
    m = (u.size() - 1) & 0xffffffffffffffff
    n = (v.size() - 1) & 0xffffffffffffffff
    k = (m - n) & 0xffffffffffffffff
    q = polynomial().init()
    _resize(q.data(), (((m - n) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff, lambda: 0.0)
    while True:
        division_impl(q, u, v, n, k)
        if not (k, k := (k - 1) & 0xffffffffffffffff)[0] != 0: break
    _resize(u.data(), n, lambda: 0.0)
    u.normalize()
    return [_cp(q), _cp(u)]
class plus():
    def __init__(self):
        pass
    def __call__(self, x, y):
        return x + y
class minus():
    def __init__(self):
        pass
    def __call__(self, x, y):
        return x - y
def quotient_remainder(dividend, divisor):
    if dividend.size() < divisor.size():
        return [polynomial().init(), _cp(dividend)]
    return division(polynomial().init_6(dividend), divisor)
class polynomial():
    def __init__(self):
        self.m_data = []
    def init(self):
        self.m_data = []
        return self
    def init_2(self, first, last):
        self.m_data = _slice(first, last)
        self.normalize()
        return self
    def init_3(self, p):
        self.m_data = p
        self.normalize()
        return self
    def init_4(self, point):
        self.m_data = []
        if point != 0.0:
            self.m_data.append(point)
        return self
    def init_5(self, p):
        self.m_data = p.m_data
        return self
    def init_6(self, p):
        self.m_data = _cp(p.m_data)
        return self
    def init_7(self, l):
        self.init_2((_cp(l), 0), (_cp(l), len(_cp(l))))
        return self
    def size(self):
        return len(self.m_data)
    def op_item(self, i):
        return (self.m_data, i)
    def op_item_2(self, i):
        return self.m_data[i]
    def data(self):
        return self.m_data
    def prime(self):
        if len(self.m_data) == 0:
            return polynomial().init_7([])
        p_data = [0.0]*((len(self.m_data) - 1) & 0xffffffffffffffff)
        for i in range(len(p_data)):
            p_data[i] = self.m_data[i + 1] * float(i + 1)
        return polynomial().init_3(p_data)
    def integrate(self):
        i_data = [0.0]*(len(self.m_data) + 1)
        i_data[0] = 0.0
        for i in range(1, len(i_data)):
            i_data[i] = _div(self.m_data[i - 1], float(i))
        return polynomial().init_3(i_data)
    def op_assign(self, p):
        self.m_data = p.m_data
        return self
    def op_assign_2(self, p):
        self.m_data = _cp(p.m_data)
        return self
    def op_iadd(self, value):
        self.addition_3(value)
        self.normalize()
        return self
    def op_isub(self, value):
        self.subtraction(value)
        self.normalize()
        return self
    def multiply(self, a, b):
        if not a.convert() or not b.convert():
            self.set_zero()
            return
        prod = [0.0]*((a.size() + b.size() - 1) & 0xffffffffffffffff)
        i = 0
        while i < a.size():
            j = 0
            while j < b.size():
                prod[i + j] += a.m_data[i] * b.m_data[j]
                j += 1
            i += 1
        _swap(self.m_data, prod)
    def op_imul(self, value):
        self.multiply(self, value)
        return self
    def convert(self):
        return not (not self.m_data)
    def set_zero(self):
        self.m_data.clear()
    def normalize(self):
        _erase(self.m_data, _padd(_find_if((self.m_data, len(self.m_data) - 1), (self.m_data, -1), (lambda x: x != 0.0)), 1), (self.m_data, len(self.m_data)))
    def addition(self, value, op):
        if len(self.m_data) < value.size():
            _resize(self.m_data, value.size(), lambda: 0.0)
        i = 0
        while i < value.size():
            self.m_data[i] = op(self.m_data[i], value.op_item_2(i))
            i += 1
        return self
    def addition_2(self, value, op):
        if len(self.m_data) < value.size():
            _resize(self.m_data, value.size(), lambda: 0.0)
        i = 0
        while i < value.size():
            self.m_data[i] = op(self.m_data[i], value.op_item_2(i))
            i += 1
        return self
    def addition_3(self, value):
        return self.addition(value, plus())
    def subtraction(self, value):
        return self.addition_2(value, minus())
def op_add_7(a, b):
    result = polynomial().init_6(a)
    result.op_iadd(b)
    return polynomial().init_5(result)
def op_add_8(a, b):
    b.op_iadd(a)
    return polynomial().init_5(b)
def op_sub_5(a, b):
    result = polynomial().init_6(a)
    result.op_isub(b)
    return polynomial().init_5(result)
def op_mul_9(a, b):
    result = polynomial().init()
    result.multiply(a, b)
    return polynomial().init_5(result)
def pow__30(base, exp):
    if exp < 0:
        return _raise_domain_error('boost::math::tools::pow<%1%>', 'Negative powers are not supported for polynomials.', base)
    result = polynomial().init_4(1.0)
    if (exp & 1) != 0:
        result.op_assign_2(base)
    while (exp := exp >> 1) != 0:
        base.op_imul(base)
        if (exp & 1) != 0:
            result.op_imul(base)
    return polynomial().init_5(result)
