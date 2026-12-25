"""vector_barycentric_rational_detail

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/detail/vector_barycentric_rational_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class vector_barycentric_rational_imp():
    def __init__(self):
        self.t_ = []
        self.y_ = []
        self.w_ = []
    def init(self, t, y, approximation_order):
        self.t_ = []
        self.y_ = []
        self.w_ = []
        self.t_ = t
        self.y_ = y
        i = 1
        while i < len(self.t_):
            i += 1
        self.calculate_weights(approximation_order)
        return self
    def calculate_weights(self, approximation_order):
        n = _s64(len(self.t_))
        _resize(self.w_, n & 0xffffffffffffffff, lambda: 0.0)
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
                    diff = self.t_[k] - self.t_[j]
                    inv_product *= diff
                if _imod(i, 2) == 0:
                    self.w_[k] += _div(1.0, inv_product)
                else:
                    self.w_[k] -= _div(1.0, inv_product)
    def __call__(self, p, t):
        _t1 = p
        for _t2 in range(len(_t1)):
            x = (_t1, _t2)
            x[0][x[1]] = 0.0
        denominator = 0.0
        i = 0
        while i < len(self.t_):
            if t == self.t_[i]:
                _asg(p, _cp(self.y_[i]))
                return
            x2 = _div(self.w_[i], t - self.t_[i])
            for j in range(len(p)):
                p[j] += x2 * self.y_[i][j]
            denominator += x2
            i += 1
        for j2 in range(len(p)):
            p[j2] = _div(p[j2], denominator)
        return
    def eval_with_prime(self, x, dxdt, t):
        self(x, t)
        numerator = [0.0]*3
        for i in range(len(x)):
            numerator[i] = 0.0
        denominator = 0.0
        i2 = 0
        while i2 < len(self.t_):
            if t == self.t_[i2]:
                sum_ = [0.0]*3
                for m in range(len(x)):
                    sum_[m] = 0.0
                j = 0
                while j < len(self.t_):
                    if j == i2:
                        j += 1
                        continue
                    for k in range(3):
                        sum_[k] += _div(self.w_[j] * (self.y_[i2][k] - self.y_[j][k]), self.t_[i2] - self.t_[j])
                    j += 1
                for k2 in range(3):
                    dxdt[k2] = _div(-sum_[k2], self.w_[i2])
                return
            tw = _div(self.w_[i2], t - self.t_[i2])
            diff = [0.0]*3
            for j2 in range(3):
                diff[j2] = _div(x[j2] - self.y_[i2][j2], t - self.t_[i2])
            for j3 in range(3):
                numerator[j3] += tw * diff[j3]
            denominator += tw
            i2 += 1
        for j4 in range(len(dxdt)):
            dxdt[j4] = _div(numerator[j4], denominator)
        return
