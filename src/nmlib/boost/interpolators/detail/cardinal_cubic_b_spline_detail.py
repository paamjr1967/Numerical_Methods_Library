"""cardinal_cubic_b_spline_detail

Copyright Nick Thompson, 2017

Translated from boost/math/interpolators/detail/cardinal_cubic_b_spline_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isnan

class cardinal_cubic_b_spline_imp():
    def __init__(self):
        self.m_beta = []
        self.m_h_inv = 0.0
        self.m_a = 0.0
        self.m_avg = 0.0
    def init(self, f, end_p, left_endpoint, step_size, left_endpoint_derivative, right_endpoint_derivative):
        self.m_beta = []
        self.m_a = left_endpoint
        self.m_avg = 0.0
        self.m_h_inv = 0.0
        length = (end_p[1] - f[1]) & 0xffffffffffffffff
        if length < 5:
            if _isnan(left_endpoint_derivative) or _isnan(right_endpoint_derivative):
                raise _logic_error('Interpolation using a cubic b spline with derivatives estimated at the endpoints requires at least 5 points.\n')
            if length < 3:
                raise _logic_error('Interpolation using a cubic b spline requires at least 3 points.\n')
        if _isnan(left_endpoint):
            raise _logic_error('Left endpoint is NAN; this is disallowed.\n')
        if left_endpoint + float(length) * step_size >= 1.7976931348623157e+308:
            raise _logic_error('Right endpoint overflows the maximum representable number of the specified precision.\n')
        if step_size <= 0.0:
            raise _logic_error('The step size must be strictly > 0.\n')
        self.m_h_inv = _div(1.0, step_size)
        a1 = left_endpoint_derivative
        if _isnan(a1):
            t0 = 4.0 * (f[0][f[1] + 1] + 0.3333333333333333 * f[0][f[1] + 3])
            t1 = (-(8.333333333333332 * f[0][f[1]] + f[0][f[1] + 4]))/4.0 - 3.0 * f[0][f[1] + 2]
            a1 = self.m_h_inv * (t0 + t1)
        b1 = right_endpoint_derivative
        if _isnan(b1):
            n = (length - 1) & 0xffffffffffffffff
            t0_2 = -4.0 * (f[0][f[1] + (n - 1)] + 0.3333333333333333 * f[0][f[1] + (n - 3)])
            t1_2 = (8.333333333333332 * f[0][f[1] + n] + f[0][f[1] + (n - 4)])/4.0 + 3.0 * f[0][f[1] + (n - 2)]
            b1 = self.m_h_inv * (t0_2 + t1_2)
        _resize(self.m_beta, length + 2, lambda: _nan)
        t = 1.0
        for i in range(length):
            if _isnan(f[0][f[1] + i]):
                err = str(str('This function you are trying to interpolate is a nan at index ') + str(_to_string(i))) + str('\n')
                raise _logic_error(err)
            self.m_avg += _div(f[0][f[1] + i] - self.m_avg, t)
            t += 1.0
        rhs = [_nan]*(length + 2)
        super_diagonal = [_nan]*(length + 2)
        rhs[0] = -2.0 * step_size * a1
        rhs[len(rhs) - 1] = -2.0 * step_size * b1
        super_diagonal[0] = 0.0
        for i2 in range(1, (len(rhs) - 1) & 0xffffffffffffffff):
            rhs[i2] = 6.0 * (f[0][f[1] + (i2 - 1)] - self.m_avg)
            super_diagonal[i2] = 1.0
        super_diagonal[1] = 0.5
        rhs[1] = (rhs[1] - rhs[0])/4.0
        for i3 in range(2, (len(rhs) - 1) & 0xffffffffffffffff):
            diagonal = 4.0 - super_diagonal[i3 - 1]
            rhs[i3] = _div(rhs[i3] - rhs[i3 - 1], diagonal)
            super_diagonal[i3] = _div(super_diagonal[i3], diagonal)
        final_subdiag = -super_diagonal[len(rhs) - 3]
        rhs[len(rhs) - 1] = _div(rhs[len(rhs) - 1] - rhs[len(rhs) - 3], final_subdiag)
        final_diag = _div(-1.0, final_subdiag)
        final_diag = final_diag - super_diagonal[len(rhs) - 2]
        rhs[len(rhs) - 1] = rhs[len(rhs) - 1] - rhs[len(rhs) - 2]
        self.m_beta[len(rhs) - 1] = _div(rhs[len(rhs) - 1], final_diag)
        for i4 in range((len(rhs) - 2) & 0xffffffffffffffff, 0, -1):
            self.m_beta[i4] = rhs[i4] - super_diagonal[i4] * self.m_beta[i4 + 1]
        self.m_beta[0] = self.m_beta[2] + rhs[0]
        return self
    def __call__(self, x):
        z = self.m_avg
        t = self.m_h_inv * (x - self.m_a) + 1.0
        k_min = max(0, ltrunc_2(_ceil(t - 2.0))) & 0xffffffffffffffff
        k_max = max(min(_s64((len(self.m_beta) - 1) & 0xffffffffffffffff), ltrunc_2(_floor(t + 2.0))), 0) & 0xffffffffffffffff
        for k in range(k_min, k_max + 1):
            z += self.m_beta[k] * b3_spline(t - float(k))
        return z
    def prime(self, x):
        z = 0.0
        t = self.m_h_inv * (x - self.m_a) + 1.0
        k_min = max(0, ltrunc_2(_ceil(t - 2.0))) & 0xffffffffffffffff
        k_max = min(_s64((len(self.m_beta) - 1) & 0xffffffffffffffff), ltrunc_2(_floor(t + 2.0))) & 0xffffffffffffffff
        for k in range(k_min, k_max + 1):
            z += self.m_beta[k] * b3_spline_prime(t - float(k))
        return z * self.m_h_inv
def b3_spline(x):
    absx = abs(x)
    if absx < 1.0:
        y = 2.0 - absx
        z = 1.0 - absx
        return 0.16666666666666666 * (y * y * y - 4.0 * z * z * z)
    if absx < 2.0:
        y2 = 2.0 - absx
        return 0.16666666666666666 * y2 * y2 * y2
    return 0.0
def b3_spline_prime(x):
    if x < 0.0:
        return -b3_spline_prime(-x)
    if x < 1.0:
        return x * (1.5 * x - 2.0)
    if x < 2.0:
        return -0.5 * (2.0 - x) * (2.0 - x)
    return 0.0

# names of other modules; imported last because the modules refer to each other
from ...special_functions.trunc import ltrunc_2
