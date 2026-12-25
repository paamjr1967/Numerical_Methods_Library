"""chebyshev_transform

(C) Copyright Nick Thompson 2017.

Translated from boost/math/special_functions/chebyshev_transform.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class dct_ii():
    def __init__(self, n):
        self.m_n = n
        self.m_fft = real_fft().init(n)
        self.m_v = [0.0]*n
        self.m_V = [0j]*(n//2 + 1)
        self.m_cos = [0.0]*(n//2 + 1)
        self.m_sin = [0.0]*(n//2 + 1)
        for k in range(0, n//2 + 1):
            x = _div(float(k), float(2 * n))
            self.m_cos[k] = cos_pi_2(x)
            self.m_sin[k] = sin_pi_2(x)
    def execute(self, x, y):
        j = 0
        while 2 * j < self.m_n:
            self.m_v[j] = x[0][x[1] + (2 * j)]
            j += 1
        j2 = 0
        while 2 * j2 + 1 < self.m_n:
            self.m_v[((self.m_n - 1) & 0xffffffffffffffff) - j2] = x[0][x[1] + (2 * j2 + 1)]
            j2 += 1
        self.m_fft.transform(self.m_v, self.m_V)
        k = 0
        while k <= self.m_n//2:
            vr = self.m_V[k].real
            vi = self.m_V[k].imag
            y[0][y[1] + k] = 2.0 * (self.m_cos[k] * vr + self.m_sin[k] * vi)
            if k != 0 and (self.m_n - k) & 0xffffffffffffffff != k:
                y[0][y[1] + (self.m_n - k)] = -2.0 * (self.m_cos[k] * vi - self.m_sin[k] * vr)
            k += 1
class chebyshev_transform():
    def __init__(self, f, a, b, tol, max_refinements):
        self.m_coeffs = []
        self.m_a = a
        self.m_b = b
        if a >= b:
            raise _domain_error('a < b is required.\n')
        bma = (b - a) * 0.5
        bpa = (b + a) * 0.5
        n = 256
        vf = []
        refinements = 0
        while refinements < max_refinements:
            _resize(vf, n, lambda: 0.0)
            _resize(self.m_coeffs, n, lambda: 0.0)
            dct = dct_ii(n)
            inv_n = _div(1.0, float(n))
            for j in range(n//2):
                y = cos_pi_2(_div(float(2 * j + 1), float(2 * n)))
                vf[j] = f(y * bma + bpa) * inv_n
                vf[((n - 1) & 0xffffffffffffffff) - j] = f(bpa - y * bma) * inv_n
            dct.execute((vf, 0), (self.m_coeffs, 0))
            max_coeff = 0.0
            for coeff in self.m_coeffs:
                if abs(coeff) > max_coeff:
                    max_coeff = abs(coeff)
            j2 = (len(self.m_coeffs) - 1) & 0xffffffffffffffff
            while _div(abs(self.m_coeffs[j2]), max_coeff) < tol:
                j2 = (j2 - 1) & 0xffffffffffffffff
            if (n - j2) & 0xffffffffffffffff > 10:
                _resize(self.m_coeffs, j2 + 1, lambda: 0.0)
                return
            n = n * 2
            refinements += 1
    def __call__(self, x):
        return chebyshev_clenshaw_recurrence((self.m_coeffs, 0), len(self.m_coeffs), self.m_a, self.m_b, x)
    def integrate(self):
        Q = self.m_coeffs[0]/2.0
        j = 2
        while j < len(self.m_coeffs):
            Q += _div(-self.m_coeffs[j], float((j + 1) * ((j - 1) & 0xffffffffffffffff)))
            j = j + 2
        return (self.m_b - self.m_a) * Q
    def coefficients(self):
        return self.m_coeffs
    def prime(self, x):
        z = _div(2.0 * x - self.m_a - self.m_b, self.m_b - self.m_a)
        dzdx = _div(2.0, self.m_b - self.m_a)
        if len(self.m_coeffs) < 2:
            return 0.0
        b2 = 0.0
        d2 = 0.0
        b1 = self.m_coeffs[len(self.m_coeffs) - 1]
        d1 = 0.0
        j = (len(self.m_coeffs) - 2) & 0xffffffffffffffff
        while j >= 1:
            tmp1 = 2.0 * z * b1 - b2 + self.m_coeffs[j]
            tmp2 = 2.0 * z * d1 - d2 + 2.0 * b1
            b2 = b1
            b1 = tmp1
            d2 = d1
            d1 = tmp2
            j = (j - 1) & 0xffffffffffffffff
        return dzdx * (z * d1 - d2 + b1)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.chebyshev import chebyshev_clenshaw_recurrence
from ..special_functions.cos_pi import cos_pi_2
from ..special_functions.sin_pi import sin_pi_2
from ..tools.fft import real_fft
