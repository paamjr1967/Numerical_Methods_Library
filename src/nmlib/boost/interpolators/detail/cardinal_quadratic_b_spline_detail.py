"""cardinal_quadratic_b_spline_detail

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/detail/cardinal_quadratic_b_spline_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def b2_spline(x):
    absx = abs(x)
    if absx < 0.5:
        y = absx - 0.5
        z = absx + 0.5
        return (2.0 - y * y - z * z)/2.0
    if absx < 1.5:
        y2 = absx - 1.5
        return (y2 * y2)/2.0
    return 0.0
def b2_spline_prime(x):
    if x < 0.0:
        return -b2_spline_prime(-x)
    if x < 0.5:
        return -2.0 * x
    if x < 1.5:
        return x - 1.5
    return 0.0
class cardinal_quadratic_b_spline_detail():
    def __init__(self):
        self.m_alpha = []
        self.m_inv_h = 0.0
        self.m_t0 = 0.0
    def init(self, y, n, t0, h, left_endpoint_derivative, right_endpoint_derivative):
        self.m_alpha = []
        self.m_inv_h = 0.0
        self.m_t0 = 0.0
        if h <= 0.0:
            raise _logic_error('Spacing must be > 0.')
        self.m_inv_h = _div(1.0, h)
        self.m_t0 = t0
        if n < 3:
            raise _logic_error('The interpolator requires at least 3 points.')
        a = 0.0
        if _isnan(left_endpoint_derivative):
            a = -3.0 * y[0][y[1]] + 4.0 * y[0][y[1] + 1] - y[0][y[1] + 2]
        else:
            a = 2.0 * h * left_endpoint_derivative
        b = 0.0
        if _isnan(right_endpoint_derivative):
            b = 3.0 * y[0][y[1] + (n - 1)] - 4.0 * y[0][y[1] + (n - 2)] + y[0][y[1] + (n - 3)]
        else:
            b = 2.0 * h * right_endpoint_derivative
        _resize(self.m_alpha, n + 2, lambda: 0.0)
        rhs = [_nan]*(n + 2)
        super_diagonal = [_nan]*(n + 2)
        rhs[0] = -a
        rhs[len(rhs) - 1] = b
        super_diagonal[0] = 0.0
        for i in range(1, (len(rhs) - 1) & 0xffffffffffffffff):
            rhs[i] = 8.0 * y[0][y[1] + (i - 1)]
            super_diagonal[i] = 1.0
        rhs[1] = (rhs[1] - rhs[0])/6.0
        super_diagonal[1] = 0.3333333333333333
        for i2 in range(2, (len(rhs) - 1) & 0xffffffffffffffff):
            diagonal = 6.0 - super_diagonal[i2 - 1]
            rhs[i2] = _div(rhs[i2] - rhs[i2 - 1], diagonal)
            super_diagonal[i2] = _div(super_diagonal[i2], diagonal)
        rhs[n + 1] = rhs[n + 1] + rhs[n - 1]
        bottom_subdiagonal = super_diagonal[n - 1]
        rhs[n + 1] = _div(rhs[n + 1] - bottom_subdiagonal * rhs[n], 1.0 - bottom_subdiagonal * super_diagonal[n])
        self.m_alpha[n + 1] = rhs[n + 1]
        for i3 in range(n, 0, -1):
            self.m_alpha[i3] = rhs[i3] - self.m_alpha[i3 + 1] * super_diagonal[i3]
        self.m_alpha[0] = self.m_alpha[2] + rhs[0]
        return self
    def __call__(self, t):
        if t < self.m_t0 or t > self.m_t0 + _div(float((len(self.m_alpha) - 2) & 0xffffffffffffffff), self.m_inv_h):
            err_msg = 'Tried to evaluate the cardinal quadratic b-spline outside the domain of of interpolation; extrapolation does not work.'
            raise _domain_error(err_msg)
        x = (t - self.m_t0) * self.m_inv_h
        j_min = _u64(_ceil(x - 0.5))
        j_max = _u64(_ceil(x + 2.5))
        if j_max >= len(self.m_alpha):
            j_max = (len(self.m_alpha) - 1) & 0xffffffffffffffff
        y = 0.0
        x += 1.0
        for j in range(j_min, j_max + 1):
            y += self.m_alpha[j] * b2_spline(x - float(j))
        return y
    def prime(self, t):
        if t < self.m_t0 or t > self.m_t0 + _div(float((len(self.m_alpha) - 2) & 0xffffffffffffffff), self.m_inv_h):
            err_msg = 'Tried to evaluate the cardinal quadratic b-spline outside the domain of of interpolation; extrapolation does not work.'
            raise _domain_error(err_msg)
        x = (t - self.m_t0) * self.m_inv_h
        j_min = _u64(_ceil(x - 0.5))
        j_max = _u64(_ceil(x + 2.5))
        if j_max >= len(self.m_alpha):
            j_max = (len(self.m_alpha) - 1) & 0xffffffffffffffff
        y = 0.0
        x += 1.0
        for j in range(j_min, j_max + 1):
            y += self.m_alpha[j] * b2_spline_prime(x - float(j))
        return y * self.m_inv_h
