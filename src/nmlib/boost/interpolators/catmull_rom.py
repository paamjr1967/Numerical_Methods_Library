"""catmull_rom

Copyright Nick Thompson, 2017

Translated from boost/math/interpolators/catmull_rom.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def alpha_distance(p1, p2, alpha):
    dsq = 0.0
    i = 0
    while i < len(p1):
        dx = p1[i] - p2[i]
        dsq += dx * dx
        i += 1
    return _pow(dsq, alpha/2.0)
class catmull_rom():
    def max_parameter(self):
        return self.m_max_s
    def __init__(self, points, closed, alpha):
        self.m_pnts = points
        self.m_s = []
        self.m_max_s = 0.0
        num_pnts = len(self.m_pnts)
        if num_pnts < 4:
            raise _domain_error('The Catmull-Rom curve requires at least 4 points.')
        if alpha < 0.0 or alpha > 1.0:
            raise _domain_error('The parametrization alpha must be in the range [0,1].')
        _resize(self.m_s, num_pnts + 3, lambda: 0.0)
        _resize(self.m_pnts, num_pnts + 3, lambda: [0.0]*3)
        self.m_pnts[num_pnts + 1] = _cp(self.m_pnts[0])
        self.m_pnts[num_pnts + 2] = _cp(self.m_pnts[1])
        tmp = _cp(self.m_pnts[num_pnts - 1])
        for i in range(num_pnts, 0, -1):
            self.m_pnts[i] = _cp(self.m_pnts[i - 1])
        self.m_pnts[0] = _cp(tmp)
        self.m_s[0] = -alpha_distance(self.m_pnts[0], self.m_pnts[1], alpha)
        if abs(self.m_s[0]) < 2.220446049250313e-16:
            raise _domain_error('The first and last point should not be the same.\n')
        self.m_s[1] = 0.0
        i2 = 2
        while i2 < len(self.m_s):
            d = alpha_distance(self.m_pnts[i2], self.m_pnts[i2 - 1], alpha)
            if abs(d) < 2.220446049250313e-16:
                raise _domain_error('The control points of the Catmull-Rom curve are too close together; this will lead to ill-conditioning.\n')
            self.m_s[i2] = self.m_s[i2 - 1] + d
            i2 += 1
        if closed:
            self.m_max_s = self.m_s[num_pnts + 1]
        else:
            self.m_max_s = self.m_s[num_pnts]
    def __call__(self, s):
        if s < 0.0 or s > self.m_max_s:
            raise _domain_error('Parameter outside bounds.')
        it = _upper_bound((self.m_s, 0), (self.m_s, len(self.m_s)), s)
        i = (_padd(it, -1)[1] - (self.m_s, 0)[1]) & 0xffffffffffffffff
        denom21 = _div(1.0, self.m_s[i + 1] - self.m_s[i])
        s0s = self.m_s[i - 1] - s
        s1s = self.m_s[i] - s
        s2s = self.m_s[i + 1] - s
        ip2 = i + 2
        if ip2 == len(self.m_s):
            ip2 = 0
        s3s = self.m_s[ip2] - s
        A1_or_A3 = [0.0]*3
        denom = _div(1.0, self.m_s[i] - self.m_s[i - 1])
        j = 0
        while j < len(self.m_pnts[0]):
            A1_or_A3[j] = denom * (s1s * self.m_pnts[i - 1][j] - s0s * self.m_pnts[i][j])
            j += 1
        A2_or_B2 = [0.0]*3
        j2 = 0
        while j2 < len(self.m_pnts[0]):
            A2_or_B2[j2] = denom21 * (s2s * self.m_pnts[i][j2] - s1s * self.m_pnts[i + 1][j2])
            j2 += 1
        B1_or_C = [0.0]*3
        denom = _div(1.0, self.m_s[i + 1] - self.m_s[i - 1])
        j3 = 0
        while j3 < len(self.m_pnts[0]):
            B1_or_C[j3] = denom * (s2s * A1_or_A3[j3] - s0s * A2_or_B2[j3])
            j3 += 1
        denom = _div(1.0, self.m_s[ip2] - self.m_s[i + 1])
        j4 = 0
        while j4 < len(self.m_pnts[0]):
            A1_or_A3[j4] = denom * (s3s * self.m_pnts[i + 1][j4] - s2s * self.m_pnts[ip2][j4])
            j4 += 1
        B2 = [0.0]*3
        denom = _div(1.0, self.m_s[ip2] - self.m_s[i])
        j5 = 0
        while j5 < len(self.m_pnts[0]):
            B2[j5] = denom * (s3s * A2_or_B2[j5] - s1s * A1_or_A3[j5])
            j5 += 1
        j6 = 0
        while j6 < len(self.m_pnts[0]):
            B1_or_C[j6] = denom21 * (s2s * B1_or_C[j6] - s1s * B2[j6])
            j6 += 1
        return B1_or_C
    def prime(self, s):
        if s < 0.0 or s > self.m_max_s:
            raise _domain_error('Parameter outside bounds.\n')
        it = _upper_bound((self.m_s, 0), (self.m_s, len(self.m_s)), s)
        i = (_padd(it, -1)[1] - (self.m_s, 0)[1]) & 0xffffffffffffffff
        A1 = [0.0]*3
        denom = _div(1.0, self.m_s[i] - self.m_s[i - 1])
        k1 = (self.m_s[i] - s) * denom
        k2 = (s - self.m_s[i - 1]) * denom
        j = 0
        while j < len(self.m_pnts[0]):
            A1[j] = k1 * self.m_pnts[i - 1][j] + k2 * self.m_pnts[i][j]
            j += 1
        A1p = [0.0]*3
        j2 = 0
        while j2 < len(self.m_pnts[0]):
            A1p[j2] = denom * (self.m_pnts[i][j2] - self.m_pnts[i - 1][j2])
            j2 += 1
        A2 = [0.0]*3
        denom = _div(1.0, self.m_s[i + 1] - self.m_s[i])
        k1 = (self.m_s[i + 1] - s) * denom
        k2 = (s - self.m_s[i]) * denom
        j3 = 0
        while j3 < len(self.m_pnts[0]):
            A2[j3] = k1 * self.m_pnts[i][j3] + k2 * self.m_pnts[i + 1][j3]
            j3 += 1
        A2p = [0.0]*3
        j4 = 0
        while j4 < len(self.m_pnts[0]):
            A2p[j4] = denom * (self.m_pnts[i + 1][j4] - self.m_pnts[i][j4])
            j4 += 1
        B1 = [0.0]*3
        j5 = 0
        while j5 < len(self.m_pnts[0]):
            B1[j5] = k1 * A1[j5] + k2 * A2[j5]
            j5 += 1
        A3 = [0.0]*3
        denom = _div(1.0, self.m_s[i + 2] - self.m_s[i + 1])
        k1 = (self.m_s[i + 2] - s) * denom
        k2 = (s - self.m_s[i + 1]) * denom
        j6 = 0
        while j6 < len(self.m_pnts[0]):
            A3[j6] = k1 * self.m_pnts[i + 1][j6] + k2 * self.m_pnts[i + 2][j6]
            j6 += 1
        A3p = [0.0]*3
        j7 = 0
        while j7 < len(self.m_pnts[0]):
            A3p[j7] = denom * (self.m_pnts[i + 2][j7] - self.m_pnts[i + 1][j7])
            j7 += 1
        B2 = [0.0]*3
        denom = _div(1.0, self.m_s[i + 2] - self.m_s[i])
        k1 = (self.m_s[i + 2] - s) * denom
        k2 = (s - self.m_s[i]) * denom
        j8 = 0
        while j8 < len(self.m_pnts[0]):
            B2[j8] = k1 * A2[j8] + k2 * A3[j8]
            j8 += 1
        B1p = [0.0]*3
        denom = _div(1.0, self.m_s[i + 1] - self.m_s[i - 1])
        j9 = 0
        while j9 < len(self.m_pnts[0]):
            B1p[j9] = denom * (A2[j9] - A1[j9] + (self.m_s[i + 1] - s) * A1p[j9] + (s - self.m_s[i - 1]) * A2p[j9])
            j9 += 1
        B2p = [0.0]*3
        denom = _div(1.0, self.m_s[i + 2] - self.m_s[i])
        j10 = 0
        while j10 < len(self.m_pnts[0]):
            B2p[j10] = denom * (A3[j10] - A2[j10] + (self.m_s[i + 2] - s) * A2p[j10] + (s - self.m_s[i]) * A3p[j10])
            j10 += 1
        Cp = [0.0]*3
        denom = _div(1.0, self.m_s[i + 1] - self.m_s[i])
        j11 = 0
        while j11 < len(self.m_pnts[0]):
            Cp[j11] = denom * (B2[j11] - B1[j11] + (self.m_s[i + 1] - s) * B1p[j11] + (s - self.m_s[i]) * B2p[j11])
            j11 += 1
        return Cp
