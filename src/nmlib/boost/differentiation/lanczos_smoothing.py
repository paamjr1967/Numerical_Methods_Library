"""lanczos_smoothing

(C) Copyright Nick Thompson 2019.

Translated from boost/math/differentiation/lanczos_smoothing.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class discrete_legendre():
    def __init__(self, n, x):
        self.m_n = n
        self.m_r = 2
        self.m_x = x
        self.m_qrm2 = 1.0
        self.m_qrm1 = x
        self.m_qrm2p = 0.0
        self.m_qrm1p = 1.0
        self.m_qrm2pp = 0.0
        self.m_qrm1pp = 0.0
    def norm_sq(self, r):
        prod = _div(2.0, float(2 * r + 1))
        for k in range(-r, r + 1):
            prod *= _div(float((2 * self.m_n + 1 + (k & 0xffffffffffffffff)) & 0xffffffffffffffff), float(2 * self.m_n))
        return prod
    def next_(self):
        N = float(2 * self.m_n + 1)
        num = float((self.m_r - 1) & 0xffffffffffffffff) * (N * N - float(((self.m_r - 1) & 0xffffffffffffffff) * ((self.m_r - 1) & 0xffffffffffffffff))) * self.m_qrm2
        tmp = _fma(float((2 * self.m_r - 1) & 0xffffffffffffffff) * self.m_x, self.m_qrm1, -_div(num, float(4 * self.m_n * self.m_n)))
        self.m_qrm2 = self.m_qrm1
        self.m_qrm1 = _div(tmp, float(self.m_r))
        self.m_r += 1
        return self.m_qrm1
    def next_prime(self):
        N = float(2 * self.m_n + 1)
        s = _div(float((self.m_r - 1) & 0xffffffffffffffff) * (N * N - float(((self.m_r - 1) & 0xffffffffffffffff) * ((self.m_r - 1) & 0xffffffffffffffff))), float(4 * self.m_n * self.m_n))
        tmp1 = _div(_fma(float((2 * self.m_r - 1) & 0xffffffffffffffff) * self.m_x, self.m_qrm1, -s * self.m_qrm2), float(self.m_r))
        tmp2 = _div(_fma(float((2 * self.m_r - 1) & 0xffffffffffffffff), _fma(self.m_x, self.m_qrm1p, self.m_qrm1), -s * self.m_qrm2p), float(self.m_r))
        self.m_qrm2 = self.m_qrm1
        self.m_qrm1 = tmp1
        self.m_qrm2p = self.m_qrm1p
        self.m_qrm1p = tmp2
        self.m_r += 1
        return self.m_qrm1p
    def next_dbl_prime(self):
        N = float(2 * self.m_n + 1)
        trm1 = float((2 * self.m_r - 1) & 0xffffffffffffffff)
        s = _div(float((self.m_r - 1) & 0xffffffffffffffff) * (N * N - float(((self.m_r - 1) & 0xffffffffffffffff) * ((self.m_r - 1) & 0xffffffffffffffff))), float(4 * self.m_n * self.m_n))
        rqrpp = _fma(trm1 * self.m_x, self.m_qrm1pp, _fma(2.0 * trm1, self.m_qrm1p, -s * self.m_qrm2pp))
        tmp1 = _div(_fma(trm1 * self.m_x, self.m_qrm1, -s * self.m_qrm2), float(self.m_r))
        tmp2 = _div(_fma(trm1, _fma(self.m_x, self.m_qrm1p, self.m_qrm1), -s * self.m_qrm2p), float(self.m_r))
        self.m_qrm2 = self.m_qrm1
        self.m_qrm1 = tmp1
        self.m_qrm2p = self.m_qrm1p
        self.m_qrm1p = tmp2
        self.m_qrm2pp = self.m_qrm1pp
        self.m_qrm1pp = _div(rqrpp, float(self.m_r))
        self.m_r += 1
        return self.m_qrm1pp
def interior_velocity_filter(n, p):
    dlp = discrete_legendre(n, 0.0)
    coeffs = [0.0]*(p + 1)
    coeffs[1] = _div(1.0, dlp.norm_sq(1))
    l = 3
    while l < p + 1:
        dlp.next_prime()
        coeffs[l] = _div(dlp.next_prime(), dlp.norm_sq(_s32(l)))
        l = l + 2
    f = [0.0]*(n + 1)
    f[0] = 0.0
    for j in range(1, len(f)):
        arg = _div(float(j), float(n))
        dlp = discrete_legendre(n, arg)
        f[j] = coeffs[1] * arg
        l2 = 3
        while l2 <= p:
            dlp.next_()
            f[j] += coeffs[l2] * dlp.next_()
            l2 = l2 + 2
        f[j] = _div(f[j], float(n * n))
    return f
def boundary_velocity_filter(n, p, s):
    coeffs = [_nan]*(p + 1)
    sn = _div(float(s), float(n))
    dlp = discrete_legendre(n, sn)
    coeffs[0] = 0.0
    coeffs[1] = _div(1.0, dlp.norm_sq(1))
    for l in range(2, p + 1):
        coeffs[l] = _div(dlp.next_prime(), dlp.norm_sq(_s32(l)))
    f = [0.0]*(2 * n + 1)
    for k in range(len(f)):
        j = float(k) - float(n)
        arg = _div(j, float(n))
        dlp = discrete_legendre(n, arg)
        f[k] = coeffs[1] * arg
        for l2 in range(2, p + 1):
            f[k] += coeffs[l2] * dlp.next_()
        f[k] = _div(f[k], float(n * n))
    return f
def acceleration_filter(n, p, s):
    coeffs = [_nan]*(p + 1)
    sn = _div(float(s), float(n))
    dlp = discrete_legendre(n, sn)
    coeffs[0] = 0.0
    coeffs[1] = 0.0
    for l in range(2, p + 1):
        coeffs[l] = _div(dlp.next_dbl_prime(), dlp.norm_sq(_s32(l)))
    f = [0.0]*(2 * n + 1)
    for k in range(len(f)):
        j = float(k) - float(n)
        arg = _div(j, float(n))
        dlp = discrete_legendre(n, arg)
        for l2 in range(2, p + 1):
            f[k] += coeffs[l2] * dlp.next_()
        f[k] = _div(f[k], float(n * n * n))
    return f
class discrete_lanczos_derivative():
    def __init__(self, spacing, n, approximation_order):
        self.m_f = []
        self.m_boundary_filters = []
        self.m_dt = spacing
        interior = interior_velocity_filter(n, approximation_order)
        _resize(self.m_f, len(interior), lambda: 0.0)
        for j in range(len(interior)):
            self.m_f[j] = _div(interior[j], self.m_dt)
        _resize(self.m_boundary_filters, n, lambda: [])
        for i in range(n):
            s = _s64(i) - _s64(n)
            bf = boundary_velocity_filter(n, approximation_order, s)
            _resize(self.m_boundary_filters[i], len(bf), lambda: 0.0)
            for j2 in range(len(bf)):
                self.m_boundary_filters[i][j2] = _div(bf[j2], self.m_dt)
    def __call__(self, v, w):
        if _peq((w, 0), (v, 0)):
            raise _logic_error('This transform cannot be performed in-place.')
        if len(v) < len(self.m_boundary_filters[0]):
            msg = str('The input vector must be at least as long as the filter length. ')
            msg = msg + str(str(str(str('The input vector has length = ') + str(_to_string(len(v)))) + str(', the filter has length ')) + str(_to_string(len(self.m_boundary_filters[0]))))
            raise _out_of_range(msg)
        if len(w) < len(v):
            msg2 = str('The output vector (containing the derivative) must be at least as long as the input vector.')
            msg2 = msg2 + str(str(str(str('The output vector has length = ') + str(_to_string(len(w)))) + str(', the input vector has length ')) + str(_to_string(len(v))))
            raise _out_of_range(msg2)
        i = 0
        while i < (len(self.m_f) - 1) & 0xffffffffffffffff:
            bf = self.m_boundary_filters[i]
            dvdt = bf[0] * v[0]
            for j in range(1, len(bf)):
                dvdt += bf[j] * v[j]
            w[i] = dvdt
            i += 1
        i2 = (len(self.m_f) - 1) & 0xffffffffffffffff
        while i2 <= (len(v) - len(self.m_f)) & 0xffffffffffffffff:
            dvdt2 = self.m_f[1] * (v[i2 + 1] - v[i2 - 1])
            j2 = 2
            while j2 < len(self.m_f):
                dvdt2 += self.m_f[j2] * (v[i2 + j2] - v[i2 - j2])
                j2 += 1
            w[i2] = dvdt2
            i2 += 1
        i3 = (((len(v) - len(self.m_f)) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff
        while i3 < len(v):
            k = _s32((((len(v) - 1) & 0xffffffffffffffff) - i3) & 0xffffffffffffffff)
            f = self.m_boundary_filters[k]
            dvdt3 = f[0] * v[len(v) - 1]
            for j3 in range(1, len(f)):
                dvdt3 += f[j3] * v[((len(v) - 1) & 0xffffffffffffffff) - j3]
            w[i3] = -dvdt3
            i3 += 1
    def call_2(self, v):
        w = [0.0]*len(v)
        self(v, w)
        return w
class discrete_lanczos_derivative_2():
    def __init__(self, spacing, n, approximation_order):
        self.m_f = []
        self.m_boundary_filters = []
        self.m_dt = spacing
        f = acceleration_filter(n, approximation_order, 0)
        _resize(self.m_f, n + 1, lambda: 0.0)
        i = 0
        while i < len(self.m_f):
            self.m_f[i] = _div(f[i + n], self.m_dt * self.m_dt)
            i += 1
        _resize(self.m_boundary_filters, n, lambda: [])
        for i2 in range(n):
            s = _s64(i2) - _s64(n)
            bf = acceleration_filter(n, approximation_order, s)
            _resize(self.m_boundary_filters[i2], len(bf), lambda: 0.0)
            for j in range(len(bf)):
                self.m_boundary_filters[i2][j] = _div(bf[j], self.m_dt * self.m_dt)
    def __call__(self, v, w):
        if _peq((w, 0), (v, 0)):
            raise _logic_error('This transform cannot be performed in-place.')
        if len(v) < len(self.m_boundary_filters[0]):
            msg = str('The input vector must be at least as long as the filter length. ')
            msg = msg + str(str(str(str('The input vector has length = ') + str(_to_string(len(v)))) + str(', the filter has length ')) + str(_to_string(len(self.m_boundary_filters[0]))))
            raise _out_of_range(msg)
        if len(w) < len(v):
            msg2 = str('The output vector (containing the derivative) must be at least as long as the input vector.')
            msg2 = msg2 + str(str(str(str('The output vector has length = ') + str(_to_string(len(w)))) + str(', the input vector has length ')) + str(_to_string(len(v))))
            raise _out_of_range(msg2)
        i = 0
        while i < (len(self.m_f) - 1) & 0xffffffffffffffff:
            bf = self.m_boundary_filters[i]
            d2vdt2 = 0.0
            for j in range(len(bf)):
                d2vdt2 += bf[j] * v[j]
            w[i] = d2vdt2
            i += 1
        i2 = (len(self.m_f) - 1) & 0xffffffffffffffff
        while i2 <= (len(v) - len(self.m_f)) & 0xffffffffffffffff:
            d2vdt2_2 = self.m_f[0] * v[i2]
            j2 = 1
            while j2 < len(self.m_f):
                d2vdt2_2 += self.m_f[j2] * (v[i2 + j2] + v[i2 - j2])
                j2 += 1
            w[i2] = d2vdt2_2
            i2 += 1
        i3 = (((len(v) - len(self.m_f)) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff
        while i3 < len(v):
            k = _s32((((len(v) - 1) & 0xffffffffffffffff) - i3) & 0xffffffffffffffff)
            bf2 = self.m_boundary_filters[k]
            d2vdt2_3 = bf2[0] * v[len(v) - 1]
            for j3 in range(1, len(bf2)):
                d2vdt2_3 += bf2[j3] * v[((len(v) - 1) & 0xffffffffffffffff) - j3]
            w[i3] = d2vdt2_3
            i3 += 1
    def call_2(self, v):
        w = [0.0]*len(v)
        self(v, w)
        return w
