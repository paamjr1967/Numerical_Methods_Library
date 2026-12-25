"""bernoulli_details

Copyright 2013 John Maddock

Translated from boost/math/special_functions/detail/bernoulli_details.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isinf

_data_31 = None
def data_31():
    global _data_31
    if _data_31 is None:
        _data_31 = bernoulli_numbers_cache()
    return _data_31
_lim = None
def lim():
    global _lim
    if _lim is None:
        _lim = find_bernoulli_overflow_limit()
    return _lim
_min_overflow_index = None
def min_overflow_index():
    global _min_overflow_index
    if _min_overflow_index is None:
        _min_overflow_index = (b2n_overflow_limit() - 1) & 0xffffffffffffffff
    return _min_overflow_index
def b2n_asymptotic(n):
    nx = float(n)
    nx2 = nx * nx
    approximate_log_of_bernoulli_bn = (0.5 + nx) * _log(nx) + (0.5 - nx) * _log(3.141592653589793) + (1.5 - nx) * 0.6931471805599453 + _div(nx * (2.0 - nx2 * 7.0 * (1.0 + nx2 * 30.0 * (nx2 * 12.0 - 1.0))), nx2 * nx2 * nx2 * 2520.0)
    return float(1 if (_idiv(n, 2) & 1) != 0 else -1) * (_raise_overflow_error('boost::math::bernoulli_b2n<%1%>(std::size_t)', None, nx) if approximate_log_of_bernoulli_bn > log_max_value() else _exp(approximate_log_of_bernoulli_bn))
def t2n_asymptotic(n):
    t2n = _div(abs(b2n_asymptotic(2 * n)), float(2 * n))
    p2 = _ldexp(1.0, n)
    if _div(1.7976931348623157e+308, p2) < t2n:
        return _raise_overflow_error('boost::math::tangent_t2n<%1%>(std::size_t)', None, float(n))
    t2n *= p2
    p2 -= 1.0
    if _div(1.7976931348623157e+308, p2) < t2n:
        return _raise_overflow_error('boost::math::tangent_t2n<%1%>(std::size_t)', None)
    t2n *= p2
    return t2n
def find_bernoulli_overflow_limit():
    return 129
def b2n_overflow_limit():
    return lim()
def tangent_scale_factor():
    return _ldexp(1.0, -1016)
class fixed_vector():
    _shared = ('m_data',)
    def __init__(self):
        self.m_data = None
        self.m_used = 0
        self.m_capacity = 0
    def init(self):
        self.m_used = 0
        self.m_data = None
        self.m_capacity = 0
        overflow_limit = 5 + b2n_overflow_limit()
        self.m_capacity = min(overflow_limit, 100000) & 0xffffffff
        self.m_data = ([0.0]*self.m_capacity, 0)
        return self
    def op_item(self, n):
        return (self.m_data[0], self.m_data[1] + n)
    def size(self):
        return self.m_used
    def resize(self, n, val):
        if n > self.m_capacity:
            raise _runtime_error('Exhausted storage for Bernoulli numbers.')
        for i in range(self.m_used, n):
            ([val], 0)
        self.m_used = n
        return True
    def resize_2(self, n):
        return self.resize(n, 0.0)
    def begin(self):
        return self.m_data
    def end(self):
        return _padd(self.m_data, self.m_used)
    def capacity(self):
        return self.m_capacity
    def clear(self):
        self.m_used = 0
class bernoulli_numbers_cache():
    def __init__(self):
        self.bn = fixed_vector().init()
        self.tn = fixed_vector().init()
        self.m_intermediates = []
        self.m_overflow_limit = 18446744073709551615
        self.m_mutex = _mutex()
        self.m_counter = _Atomic(0)
        self.m_current_precision = _Atomic(53)
    def tangent(self, m):
        if not self.tn.resize(m & 0xffffffff, 0.0):
            return False
        prev_size = len(self.m_intermediates)
        _resize(self.m_intermediates, m, lambda: 0.0)
        if prev_size == 0:
            self.m_intermediates[1] = tangent_scale_factor()
            _wr(self.tn.op_item(0), 0.0)
            _wr(self.tn.op_item(1), tangent_scale_factor())
        for i in range(max(2, prev_size), m):
            overflow_check = False
            if i >= min_overflow_index() and _div(1.7976931348623157e+308, float((i - 1) & 0xffffffffffffffff)) < self.m_intermediates[1]:
                _fill(_padd(self.tn.begin(), i), self.tn.end(), 1.7976931348623157e+308)
                break
            self.m_intermediates[1] = self.m_intermediates[1] * float((i - 1) & 0xffffffffffffffff)
            for j in range(2, i + 1):
                overflow_check = i >= min_overflow_index() and (((_div(1.7976931348623157e+308, float((i - j) & 0xffffffffffffffff)) < self.m_intermediates[j] or _div(1.7976931348623157e+308, float((((i - j) & 0xffffffffffffffff) + 2) & 0xffffffffffffffff)) < self.m_intermediates[j - 1]) or 1.7976931348623157e+308 - self.m_intermediates[j] * float((i - j) & 0xffffffffffffffff) < self.m_intermediates[j - 1] * float((((i - j) & 0xffffffffffffffff) + 2) & 0xffffffffffffffff)) or _isinf(self.m_intermediates[j]))
                if overflow_check:
                    _fill(_padd(self.tn.begin(), i), self.tn.end(), 1.7976931348623157e+308)
                    break
                self.m_intermediates[j] = self.m_intermediates[j] * float((i - j) & 0xffffffffffffffff) + self.m_intermediates[j - 1] * float((((i - j) & 0xffffffffffffffff) + 2) & 0xffffffffffffffff)
            if overflow_check:
                break
            _wr(self.tn.op_item(i & 0xffffffff), self.m_intermediates[i])
        return True
    def tangent_numbers_series(self, m):
        old_size = self.bn.size()
        if not self.tangent(m):
            return False
        if not self.bn.resize_2(m & 0xffffffff):
            return False
        if not (old_size != 0):
            _wr(self.bn.op_item(0), 1.0)
            old_size = 1
        power_two = _ldexp(1.0, _s32(2 * old_size))
        i = old_size
        while i < m:
            b = float(i * 2)
            b = _div(b, power_two * tangent_scale_factor())
            b = _div(b, power_two - 1.0)
            overflow_check = i >= min_overflow_index() and _div(1.7976931348623157e+308, (_t2 := self.tn.op_item(i & 0xffffffff))[0][_t2[1]]) < b
            if overflow_check:
                self.m_overflow_limit = i
                while i < m:
                    b = _inf
                    _wr(self.bn.op_item(i & 0xffffffff), b if (i % 2) != 0 else -b)
                    i += 1
                break
            b *= (_t4 := self.tn.op_item(i & 0xffffffff))[0][_t4[1]]
            power_two = _ldexp(power_two, 2)
            b_neg = i % 2 == 0
            _wr(self.bn.op_item(i & 0xffffffff), b if not b_neg else -b)
            i += 1
        return True
    def copy_tangent_numbers(self, out, start, n):
        if start + n > self.bn.capacity():
            if start < self.bn.capacity():
                out = self.copy_tangent_numbers(out, start, (self.bn.capacity() - start) & 0xffffffffffffffff)
                n = (n - ((self.bn.capacity() - start) & 0xffffffffffffffff)) & 0xffffffffffffffff
                start = self.bn.capacity()
            if start < b2n_overflow_limit() + 2:
                while n != 0:
                    out[0][out[1]] = t2n_asymptotic(_s32(start & 0xffffffff))
                    out = (out[0], out[1] + 1)
                    start += 1
                    n = (n - 1) & 0xffffffffffffffff
            while n != 0:
                out[0][out[1]] = _raise_overflow_error('boost::math::bernoulli_b2n<%1%>(std::size_t)', None, float(start))
                out = (out[0], out[1] + 1)
                start += 1
                n = (n - 1) & 0xffffffffffffffff
            return out
        if self.m_counter.load() & 0xffffffffffffffff < start + n or self.m_current_precision.load() < 53:
            l = None
            if self.m_counter.load() & 0xffffffffffffffff < start + n or self.m_current_precision.load() < 53:
                if self.m_current_precision.load() < 53:
                    self.bn.clear()
                    self.tn.clear()
                    self.m_intermediates.clear()
                    self.m_counter.store(0)
                    self.m_current_precision.store(53)
                if start + n >= self.bn.size():
                    new_size = min(max(max(start + n, self.bn.size() + 20), 50), self.bn.capacity())
                    if not self.tangent_numbers_series(new_size):
                        return _fill_n(out, n, _raise_evaluation_error('boost::math::bernoulli_b2n<%1%>(std::size_t)', 'Unable to allocate Bernoulli numbers cache for %1% values', float(start + n)))
                self.m_counter.store(_s32(self.bn.size()))
        for i in range(start, start + n):
            if i >= self.m_overflow_limit:
                out[0][out[1]] = _raise_overflow_error('boost::math::bernoulli_b2n<%1%>(std::size_t)', None, float(i))
            else:
                if 1.7976931348623157e+308 * tangent_scale_factor() < (_t1 := self.tn.op_item(i & 0xffffffff))[0][_t1[1]]:
                    out[0][out[1]] = _raise_overflow_error('boost::math::bernoulli_b2n<%1%>(std::size_t)', None, float(i))
                else:
                    out[0][out[1]] = _div((_t2 := self.tn.op_item(i & 0xffffffff))[0][_t2[1]], tangent_scale_factor())
            out = (out[0], out[1] + 1)
        return out
def get_bernoulli_numbers_cache():
    return data_31()

# names of other modules; imported last because the modules refer to each other
from ...tools.precision import log_max_value
