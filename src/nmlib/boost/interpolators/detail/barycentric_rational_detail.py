"""barycentric_rational_detail

Copyright Nick Thompson, 2017

Translated from boost/math/interpolators/detail/barycentric_rational_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isnan

class barycentric_rational_imp():
    def __init__(self):
        self.m_x = []
        self.m_y = []
        self.m_w = []
    def init(self, start_x, end_x, start_y, approximation_order):
        self.m_x = []
        self.m_y = []
        self.m_w = []
        n = end_x[1] - start_x[1]
        if approximation_order >= n & 0xffffffffffffffff:
            raise _domain_error('Approximation order must be < data length.')
        _resize(self.m_x, n & 0xffffffffffffffff, lambda: 0.0)
        _resize(self.m_y, n & 0xffffffffffffffff, lambda: 0.0)
        i = 0
        while not _peq(start_x, end_x):
            if _isnan(start_x[0][start_x[1]]):
                msg = str(str(str('x[')) + str(_to_string(i))) + str('] is a NAN')
                raise _domain_error(msg)
            if _isnan(start_y[0][start_y[1]]):
                msg2 = str(str(str('y[')) + str(_to_string(i))) + str('] is a NAN')
                raise _domain_error(msg2)
            self.m_x[i] = start_x[0][start_x[1]]
            self.m_y[i] = start_y[0][start_y[1]]
            start_x = (start_x[0], start_x[1] + 1)
            start_y = (start_y[0], start_y[1] + 1)
            i += 1
        self.calculate_weights(approximation_order)
        return self
    def calculate_weights(self, approximation_order):
        n = _s64(len(self.m_x))
        _resize(self.m_w, n & 0xffffffffffffffff, lambda: 0.0)
        for k in range(n):
            i_min = max(k - _s64(approximation_order), 0)
            i_max = k
            if k >= n - _s64(approximation_order):
                i_max = _s64(((((n & 0xffffffffffffffff) - approximation_order) & 0xffffffffffffffff) - 1) & 0xffffffffffffffff)
            for i in range(i_min, i_max + 1):
                inv_product = 1.0
                j_max = min(_s64(((i & 0xffffffffffffffff) + approximation_order) & 0xffffffffffffffff), n - 1)
                for j in range(i, j_max + 1):
                    if j == k:
                        continue
                    diff = self.m_x[k] - self.m_x[j]
                    if abs(diff) < 2.2250738585072014e-308:
                        msg = str(str(str(str(str(str(str('Spacing between  x[')) + str(_to_string(k))) + str(str('] and x['))) + str(_to_string(i))) + str(str('] is '))) + str(str('smaller than the epsilon of '))) + str(str(('the integer type')))
                        raise _logic_error(msg)
                    inv_product *= diff
                if _imod(i, 2) == 0:
                    self.m_w[k] += _div(1.0, inv_product)
                else:
                    self.m_w[k] -= _div(1.0, inv_product)
    def __call__(self, x):
        numerator = 0.0
        denominator = 0.0
        i = 0
        while i < len(self.m_x):
            if x == self.m_x[i]:
                return self.m_y[i]
            t = _div(self.m_w[i], x - self.m_x[i])
            numerator += t * self.m_y[i]
            denominator += t
            i += 1
        return _div(numerator, denominator)
    def prime(self, x):
        rx = self(x)
        numerator = 0.0
        denominator = 0.0
        i = 0
        while i < len(self.m_x):
            if x == self.m_x[i]:
                sum_ = 0.0
                j = 0
                while j < len(self.m_x):
                    if j == i:
                        j += 1
                        continue
                    sum_ += _div(self.m_w[j] * (self.m_y[i] - self.m_y[j]), self.m_x[i] - self.m_x[j])
                    j += 1
                return _div(-sum_, self.m_w[i])
            t = _div(self.m_w[i], x - self.m_x[i])
            diff = _div(rx - self.m_y[i], x - self.m_x[i])
            numerator += t * diff
            denominator += t
            i += 1
        return _div(numerator, denominator)
