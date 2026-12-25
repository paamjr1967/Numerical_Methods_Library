"""cardinal_quintic_b_spline_detail

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/detail/cardinal_quintic_b_spline_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class cardinal_quintic_b_spline_detail():
    def __init__(self):
        self.m_alpha = []
        self.m_inv_h = 0.0
        self.m_t0 = 0.0
    def init(self, y, n, t0, h, left_endpoint_derivatives, right_endpoint_derivatives):
        self.m_alpha = []
        self.m_inv_h = 0.0
        self.m_t0 = 0.0
        if h <= 0.0:
            raise _logic_error('Spacing must be > 0.')
        self.m_inv_h = _div(1.0, h)
        self.m_t0 = t0
        if n < 8:
            raise _logic_error('The quintic B-spline interpolator requires at least 8 points.')
        if _isnan(left_endpoint_derivatives[0]):
            tmp = (-49.0 * y[0][y[1]])/20.0 + 6.0 * y[0][y[1] + 1] - (15.0 * y[0][y[1] + 2])/2.0 + (20.0 * y[0][y[1] + 3])/3.0 - (15.0 * y[0][y[1] + 4])/4.0 + (6.0 * y[0][y[1] + 5])/5.0 - y[0][y[1] + 6]/6.0
            left_endpoint_derivatives[0] = _div(tmp, h)
        if _isnan(right_endpoint_derivatives[0]):
            tmp2 = (49.0 * y[0][y[1] + (n - 1)])/20.0 - 6.0 * y[0][y[1] + (n - 2)] + (15.0 * y[0][y[1] + (n - 3)])/2.0 - (20.0 * y[0][y[1] + (n - 4)])/3.0 + (15.0 * y[0][y[1] + (n - 5)])/4.0 - (6.0 * y[0][y[1] + (n - 6)])/5.0 + y[0][y[1] + (n - 7)]/6.0
            right_endpoint_derivatives[0] = _div(tmp2, h)
        if _isnan(left_endpoint_derivatives[1]):
            tmp3 = (469.0 * y[0][y[1]])/90.0 - (223.0 * y[0][y[1] + 1])/10.0 + (879.0 * y[0][y[1] + 2])/20.0 - (949.0 * y[0][y[1] + 3])/18.0 + 41.0 * y[0][y[1] + 4] - (201.0 * y[0][y[1] + 5])/10.0 + (1019.0 * y[0][y[1] + 6])/180.0 - (7.0 * y[0][y[1] + 7])/10.0
            left_endpoint_derivatives[1] = _div(tmp3, h * h)
        if _isnan(right_endpoint_derivatives[1]):
            tmp4 = (469.0 * y[0][y[1] + (n - 1)])/90.0 - (223.0 * y[0][y[1] + (n - 2)])/10.0 + (879.0 * y[0][y[1] + (n - 3)])/20.0 - (949.0 * y[0][y[1] + (n - 4)])/18.0 + 41.0 * y[0][y[1] + (n - 5)] - (201.0 * y[0][y[1] + (n - 6)])/10.0 + (1019.0 * y[0][y[1] + (n - 7)])/180.0 - (7.0 * y[0][y[1] + (n - 8)])/10.0
            right_endpoint_derivatives[1] = _div(tmp4, h * h)
        rhs = [0.0]*(n + 4)
        rhs[0] = 20.0 * y[0][y[1]] - 12.0 * h * left_endpoint_derivatives[0] + 2.0 * h * h * left_endpoint_derivatives[1]
        rhs[1] = 60.0 * y[0][y[1]] - 12.0 * h * left_endpoint_derivatives[0]
        for i in range(2, n + 2):
            rhs[i] = 120.0 * y[0][y[1] + (i - 2)]
        rhs[n + 2] = 60.0 * y[0][y[1] + (n - 1)] + 12.0 * h * right_endpoint_derivatives[0]
        rhs[n + 3] = 20.0 * y[0][y[1] + (n - 1)] + 12.0 * h * right_endpoint_derivatives[0] + 2.0 * h * h * right_endpoint_derivatives[1]
        diagonal = [66.0]*(n + 4)
        diagonal[0] = 1.0
        diagonal[1] = 18.0
        diagonal[n + 2] = 18.0
        diagonal[n + 3] = 1.0
        first_superdiagonal = [26.0]*(n + 4)
        first_superdiagonal[0] = 10.0
        first_superdiagonal[1] = 33.0
        first_superdiagonal[n + 2] = 1.0
        first_superdiagonal[n + 3] = _nan
        second_superdiagonal = [1.0]*(n + 4)
        second_superdiagonal[0] = 9.0
        second_superdiagonal[1] = 8.0
        second_superdiagonal[n + 2] = _nan
        second_superdiagonal[n + 3] = _nan
        first_subdiagonal = [26.0]*(n + 4)
        first_subdiagonal[0] = _nan
        first_subdiagonal[1] = 1.0
        first_subdiagonal[n + 2] = 33.0
        first_subdiagonal[n + 3] = 10.0
        second_subdiagonal = [1.0]*(n + 4)
        second_subdiagonal[0] = _nan
        second_subdiagonal[1] = _nan
        second_subdiagonal[n + 2] = 8.0
        second_subdiagonal[n + 3] = 9.0
        for i2 in range(n + 2):
            di = diagonal[i2]
            diagonal[i2] = 1.0
            first_superdiagonal[i2] = _div(first_superdiagonal[i2], di)
            second_superdiagonal[i2] = _div(second_superdiagonal[i2], di)
            rhs[i2] = _div(rhs[i2], di)
            nfsub = -first_subdiagonal[i2 + 1]
            first_subdiagonal[i2 + 1] = _div(first_subdiagonal[i2 + 1], nfsub)
            diagonal[i2 + 1] = _div(diagonal[i2 + 1], nfsub)
            first_superdiagonal[i2 + 1] = _div(first_superdiagonal[i2 + 1], nfsub)
            second_superdiagonal[i2 + 1] = _div(second_superdiagonal[i2 + 1], nfsub)
            rhs[i2 + 1] = _div(rhs[i2 + 1], nfsub)
            diagonal[i2 + 1] += first_superdiagonal[i2]
            first_superdiagonal[i2 + 1] += second_superdiagonal[i2]
            rhs[i2 + 1] += rhs[i2]
            first_subdiagonal[i2 + 1] = 0.0
            nssub = -second_subdiagonal[i2 + 2]
            first_subdiagonal[i2 + 2] = _div(first_subdiagonal[i2 + 2], nssub)
            diagonal[i2 + 2] = _div(diagonal[i2 + 2], nssub)
            first_superdiagonal[i2 + 2] = _div(first_superdiagonal[i2 + 2], nssub)
            second_superdiagonal[i2 + 2] = _div(second_superdiagonal[i2 + 2], nssub)
            rhs[i2 + 2] = _div(rhs[i2 + 2], nssub)
            first_subdiagonal[i2 + 2] += first_superdiagonal[i2]
            diagonal[i2 + 2] += second_superdiagonal[i2]
            rhs[i2 + 2] += rhs[i2]
            second_subdiagonal[i2 + 2] = 0.0
        dnp2 = diagonal[n + 2]
        diagonal[n + 2] = 1.0
        first_superdiagonal[n + 2] = _div(first_superdiagonal[n + 2], dnp2)
        rhs[n + 2] = _div(rhs[n + 2], dnp2)
        nfsubnp3 = -first_subdiagonal[n + 3]
        diagonal[n + 3] = _div(diagonal[n + 3], nfsubnp3)
        rhs[n + 3] = _div(rhs[n + 3], nfsubnp3)
        diagonal[n + 3] += first_superdiagonal[n + 2]
        rhs[n + 3] += rhs[n + 2]
        _resize(self.m_alpha, n + 4, lambda: _nan)
        self.m_alpha[n + 3] = _div(rhs[n + 3], diagonal[n + 3])
        self.m_alpha[n + 2] = rhs[n + 2] - first_superdiagonal[n + 2] * self.m_alpha[n + 3]
        for i3 in range(_s64(n + 1), 0 - 1, -1):
            self.m_alpha[i3] = rhs[i3] - first_superdiagonal[i3] * self.m_alpha[i3 + 1] - second_superdiagonal[i3] * self.m_alpha[i3 + 2]
        return self
    def __call__(self, t):
        if t < self.m_t0 or t > self.m_t0 + _div(float((len(self.m_alpha) - 5) & 0xffffffffffffffff), self.m_inv_h):
            err_msg = 'Tried to evaluate the cardinal quintic b-spline outside the domain of of interpolation; extrapolation does not work.'
            raise _domain_error(err_msg)
        x = (t - self.m_t0) * self.m_inv_h
        j_min = max(0, _i64(_ceil(x - 1.0)))
        j_max = min(_s64((len(self.m_alpha) - 1) & 0xffffffffffffffff), _i64(_floor(x + 5.0)))
        s = 0.0
        for j in range(j_min, j_max + 1):
            s += self.m_alpha[j] * cardinal_b_spline_6(x - float(j) + 2.0)
        return s
    def prime(self, t):
        if t < self.m_t0 or t > self.m_t0 + _div(float((len(self.m_alpha) - 5) & 0xffffffffffffffff), self.m_inv_h):
            err_msg = 'Tried to evaluate the cardinal quintic b-spline outside the domain of of interpolation; extrapolation does not work.'
            raise _domain_error(err_msg)
        x = (t - self.m_t0) * self.m_inv_h
        j_min = max(0, _i64(_ceil(x - 1.0)))
        j_max = min(_s64((len(self.m_alpha) - 1) & 0xffffffffffffffff), _i64(_floor(x + 5.0)))
        s = 0.0
        for j in range(j_min, j_max + 1):
            s += self.m_alpha[j] * cardinal_b_spline_prime_4(x - float(j) + 2.0)
        return s * self.m_inv_h

# names of other modules; imported last because the modules refer to each other
from ...special_functions.cardinal_b_spline import cardinal_b_spline_6, cardinal_b_spline_prime_4
