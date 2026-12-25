"""fft

Copyright Nick Thompson 2026.

Translated from boost/math/tools/fft.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def conj_3(z):
    return complex(z.real, -z.imag)
def mul(a, b):
    return complex(a.real * b.real - a.imag * b.imag, a.real * b.imag + a.imag * b.real)
def mul_conj(a, b):
    return complex(a.real * b.real - a.imag * b.imag, -(a.real * b.imag + a.imag * b.real))
def cis_pi(p, q):
    p = p % (2 * q)
    negate_cos = False
    negate_sin = False
    if p >= q:
        p = (p - q) & 0xffffffffffffffff
        negate_cos = True
        negate_sin = True
    if 2 * p > q:
        p = (q - p) & 0xffffffffffffffff
        negate_cos = not negate_cos
    c = 0.0
    s = 0.0
    if 4 * p > q:
        x = _div(float((q - 2 * p) & 0xffffffffffffffff), float(2 * q))
        c = sin_pi_2(x)
        s = cos_pi_2(x)
    else:
        x2 = _div(float(p), float(q))
        c = cos_pi_2(x2)
        s = sin_pi_2(x2)
    if negate_cos:
        c = -c
    if negate_sin:
        s = -s
    return complex(c, s)
def prime_factors(n):
    f = []
    p = 2
    while p * p <= n:
        while n % p == 0:
            f.append(p)
            n = n//p
        p += 1
    if n > 1:
        f.append(n)
    return f
def is_smooth(n):
    f = prime_factors(n)
    return not f or f[-1] <= 97
def next_5_smooth(n):
    m = n
    while True:
        r = m
        for p in [2, 3, 5]:
            while r % p == 0:
                r = r//p
        if r == 1:
            return m
        m += 1
def convolution_length(n):
    smooth = next_5_smooth(n)
    power_of_two = 1
    while power_of_two < n:
        power_of_two = (power_of_two << 1) & 0xffffffffffffffff
    return power_of_two if 5 * power_of_two <= 6 * smooth else smooth
def butterfly_apply(a, c, s):
    h = 1
    sum_ = [0j]*2
    diff = [0j]*2
    y0 = a[0][a[1]]
    for t in range(1, 2):
        sum_[t] = a[0][a[1] + t] + a[0][a[1] + (3 - t)]
        diff[t] = a[0][a[1] + t] - a[0][a[1] + (3 - t)]
        y0 = y0 + sum_[t]
    for u in range(1, 2):
        even_re = a[0][a[1]].real
        even_im = a[0][a[1]].imag
        odd_re = 0.0
        odd_im = 0.0
        for t2 in range(1, 2):
            k = (t2 * u) % 3
            even_re += sum_[t2].real * c[0][c[1] + k]
            even_im += sum_[t2].imag * c[0][c[1] + k]
            odd_re += diff[t2].real * s[0][s[1] + k]
            odd_im += diff[t2].imag * s[0][s[1] + k]
        a[0][a[1] + u] = complex(even_re + odd_im, even_im - odd_re)
        a[0][a[1] + (3 - u)] = complex(even_re - odd_im, even_im + odd_re)
    a[0][a[1]] = y0
def butterfly_apply_2(a, c, s):
    h = 2
    sum_ = [0j]*3
    diff = [0j]*3
    y0 = a[0][a[1]]
    for t in range(1, 3):
        sum_[t] = a[0][a[1] + t] + a[0][a[1] + (5 - t)]
        diff[t] = a[0][a[1] + t] - a[0][a[1] + (5 - t)]
        y0 = y0 + sum_[t]
    for u in range(1, 3):
        even_re = a[0][a[1]].real
        even_im = a[0][a[1]].imag
        odd_re = 0.0
        odd_im = 0.0
        for t2 in range(1, 3):
            k = (t2 * u) % 5
            even_re += sum_[t2].real * c[0][c[1] + k]
            even_im += sum_[t2].imag * c[0][c[1] + k]
            odd_re += diff[t2].real * s[0][s[1] + k]
            odd_im += diff[t2].imag * s[0][s[1] + k]
        a[0][a[1] + u] = complex(even_re + odd_im, even_im - odd_re)
        a[0][a[1] + (5 - u)] = complex(even_re - odd_im, even_im + odd_re)
    a[0][a[1]] = y0
def butterfly_apply_3(a, c, s):
    h = 3
    sum_ = [0j]*4
    diff = [0j]*4
    y0 = a[0][a[1]]
    for t in range(1, 4):
        sum_[t] = a[0][a[1] + t] + a[0][a[1] + (7 - t)]
        diff[t] = a[0][a[1] + t] - a[0][a[1] + (7 - t)]
        y0 = y0 + sum_[t]
    for u in range(1, 4):
        even_re = a[0][a[1]].real
        even_im = a[0][a[1]].imag
        odd_re = 0.0
        odd_im = 0.0
        for t2 in range(1, 4):
            k = (t2 * u) % 7
            even_re += sum_[t2].real * c[0][c[1] + k]
            even_im += sum_[t2].imag * c[0][c[1] + k]
            odd_re += diff[t2].real * s[0][s[1] + k]
            odd_im += diff[t2].imag * s[0][s[1] + k]
        a[0][a[1] + u] = complex(even_re + odd_im, even_im - odd_re)
        a[0][a[1] + (7 - u)] = complex(even_re - odd_im, even_im + odd_re)
    a[0][a[1]] = y0
def butterfly_apply_4(a, c, s):
    h = 5
    sum_ = [0j]*6
    diff = [0j]*6
    y0 = a[0][a[1]]
    for t in range(1, 6):
        sum_[t] = a[0][a[1] + t] + a[0][a[1] + (11 - t)]
        diff[t] = a[0][a[1] + t] - a[0][a[1] + (11 - t)]
        y0 = y0 + sum_[t]
    for u in range(1, 6):
        even_re = a[0][a[1]].real
        even_im = a[0][a[1]].imag
        odd_re = 0.0
        odd_im = 0.0
        for t2 in range(1, 6):
            k = (t2 * u) % 11
            even_re += sum_[t2].real * c[0][c[1] + k]
            even_im += sum_[t2].imag * c[0][c[1] + k]
            odd_re += diff[t2].real * s[0][s[1] + k]
            odd_im += diff[t2].imag * s[0][s[1] + k]
        a[0][a[1] + u] = complex(even_re + odd_im, even_im - odd_re)
        a[0][a[1] + (11 - u)] = complex(even_re - odd_im, even_im + odd_re)
    a[0][a[1]] = y0
def butterfly_apply_5(a, c, s):
    h = 6
    sum_ = [0j]*7
    diff = [0j]*7
    y0 = a[0][a[1]]
    for t in range(1, 7):
        sum_[t] = a[0][a[1] + t] + a[0][a[1] + (13 - t)]
        diff[t] = a[0][a[1] + t] - a[0][a[1] + (13 - t)]
        y0 = y0 + sum_[t]
    for u in range(1, 7):
        even_re = a[0][a[1]].real
        even_im = a[0][a[1]].imag
        odd_re = 0.0
        odd_im = 0.0
        for t2 in range(1, 7):
            k = (t2 * u) % 13
            even_re += sum_[t2].real * c[0][c[1] + k]
            even_im += sum_[t2].imag * c[0][c[1] + k]
            odd_re += diff[t2].real * s[0][s[1] + k]
            odd_im += diff[t2].imag * s[0][s[1] + k]
        a[0][a[1] + u] = complex(even_re + odd_im, even_im - odd_re)
        a[0][a[1] + (13 - u)] = complex(even_re - odd_im, even_im + odd_re)
    a[0][a[1]] = y0
def butterfly_apply_6(a, _a, _a2):
    t = a[0][a[1]]
    a[0][a[1]] = t + a[0][a[1] + 1]
    a[0][a[1] + 1] = t - a[0][a[1] + 1]
def butterfly_apply_7(a, _a, _a2):
    s02 = a[0][a[1]] + a[0][a[1] + 2]
    d02 = a[0][a[1]] - a[0][a[1] + 2]
    s13 = a[0][a[1] + 1] + a[0][a[1] + 3]
    d13 = a[0][a[1] + 1] - a[0][a[1] + 3]
    r = complex(d13.imag, -d13.real)
    a[0][a[1]] = s02 + s13
    a[0][a[1] + 1] = d02 + r
    a[0][a[1] + 2] = s02 - s13
    a[0][a[1] + 3] = d02 - r
def stockham_stage(x, y, m, s, twiddles, c, sn):
    a = [0j]*2
    if s == 1:
        for p in range(m):
            for t in range(2):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply_6((a, 0), c, sn)
            w = _padd(twiddles, p * 1)
            y[0][y[1] + (2 * p)] = a[0]
            for u in range(1, 2):
                y[0][y[1] + (2 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(2):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply_6((a, 0), c, sn)
        for u2 in range(2):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 1)
        for q2 in range(s):
            for t3 in range(2):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply_6((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 2 * p2)] = a[0]
            for u3 in range(1, 2):
                y[0][y[1] + (q2 + s * (2 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def stockham_stage_2(x, y, m, s, twiddles, c, sn):
    a = [0j]*3
    if s == 1:
        for p in range(m):
            for t in range(3):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply((a, 0), c, sn)
            w = _padd(twiddles, p * 2)
            y[0][y[1] + (3 * p)] = a[0]
            for u in range(1, 3):
                y[0][y[1] + (3 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(3):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply((a, 0), c, sn)
        for u2 in range(3):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 2)
        for q2 in range(s):
            for t3 in range(3):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 3 * p2)] = a[0]
            for u3 in range(1, 3):
                y[0][y[1] + (q2 + s * (3 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def stockham_stage_3(x, y, m, s, twiddles, c, sn):
    a = [0j]*4
    if s == 1:
        for p in range(m):
            for t in range(4):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply_7((a, 0), c, sn)
            w = _padd(twiddles, p * 3)
            y[0][y[1] + (4 * p)] = a[0]
            for u in range(1, 4):
                y[0][y[1] + (4 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(4):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply_7((a, 0), c, sn)
        for u2 in range(4):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 3)
        for q2 in range(s):
            for t3 in range(4):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply_7((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 4 * p2)] = a[0]
            for u3 in range(1, 4):
                y[0][y[1] + (q2 + s * (4 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def stockham_stage_4(x, y, m, s, twiddles, c, sn):
    a = [0j]*5
    if s == 1:
        for p in range(m):
            for t in range(5):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply_2((a, 0), c, sn)
            w = _padd(twiddles, p * 4)
            y[0][y[1] + (5 * p)] = a[0]
            for u in range(1, 5):
                y[0][y[1] + (5 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(5):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply_2((a, 0), c, sn)
        for u2 in range(5):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 4)
        for q2 in range(s):
            for t3 in range(5):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply_2((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 5 * p2)] = a[0]
            for u3 in range(1, 5):
                y[0][y[1] + (q2 + s * (5 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def stockham_stage_5(x, y, m, s, twiddles, c, sn):
    a = [0j]*7
    if s == 1:
        for p in range(m):
            for t in range(7):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply_3((a, 0), c, sn)
            w = _padd(twiddles, p * 6)
            y[0][y[1] + (7 * p)] = a[0]
            for u in range(1, 7):
                y[0][y[1] + (7 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(7):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply_3((a, 0), c, sn)
        for u2 in range(7):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 6)
        for q2 in range(s):
            for t3 in range(7):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply_3((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 7 * p2)] = a[0]
            for u3 in range(1, 7):
                y[0][y[1] + (q2 + s * (7 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def stockham_stage_6(x, y, m, s, twiddles, c, sn):
    a = [0j]*11
    if s == 1:
        for p in range(m):
            for t in range(11):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply_4((a, 0), c, sn)
            w = _padd(twiddles, p * 10)
            y[0][y[1] + (11 * p)] = a[0]
            for u in range(1, 11):
                y[0][y[1] + (11 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(11):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply_4((a, 0), c, sn)
        for u2 in range(11):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 10)
        for q2 in range(s):
            for t3 in range(11):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply_4((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 11 * p2)] = a[0]
            for u3 in range(1, 11):
                y[0][y[1] + (q2 + s * (11 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def stockham_stage_7(x, y, m, s, twiddles, c, sn):
    a = [0j]*13
    if s == 1:
        for p in range(m):
            for t in range(13):
                a[t] = x[0][x[1] + (p + t * m)]
            butterfly_apply_5((a, 0), c, sn)
            w = _padd(twiddles, p * 12)
            y[0][y[1] + (13 * p)] = a[0]
            for u in range(1, 13):
                y[0][y[1] + (13 * p + u)] = mul(a[u], w[0][w[1] + (u - 1)])
        return
    for q in range(s):
        for t2 in range(13):
            a[t2] = x[0][x[1] + (q + s * t2 * m)]
        butterfly_apply_5((a, 0), c, sn)
        for u2 in range(13):
            y[0][y[1] + (q + s * u2)] = a[u2]
    for p2 in range(1, m):
        w2 = _padd(twiddles, p2 * 12)
        for q2 in range(s):
            for t3 in range(13):
                a[t3] = x[0][x[1] + (q2 + s * (p2 + t3 * m))]
            butterfly_apply_5((a, 0), c, sn)
            y[0][y[1] + (q2 + s * 13 * p2)] = a[0]
            for u3 in range(1, 13):
                y[0][y[1] + (q2 + s * (13 * p2 + u3))] = mul(a[u3], w2[0][w2[1] + (u3 - 1)])
def generic_butterfly(a, R, c, sn, sum_, diff):
    h = ((R - 1) & 0xffffffffffffffff)//2
    y0 = a[0][a[1]]
    for t in range(1, h + 1):
        sum_[0][sum_[1] + t] = a[0][a[1] + t] + a[0][a[1] + (R - t)]
        diff[0][diff[1] + t] = a[0][a[1] + t] - a[0][a[1] + (R - t)]
        y0 = y0 + sum_[0][sum_[1] + t]
    for u in range(1, h + 1):
        even_re = a[0][a[1]].real
        even_im = a[0][a[1]].imag
        odd_re = 0.0
        odd_im = 0.0
        k = 0
        for t2 in range(1, h + 1):
            k = k + u
            if k >= R:
                k = (k - R) & 0xffffffffffffffff
            even_re += sum_[0][sum_[1] + t2].real * c[0][c[1] + k]
            even_im += sum_[0][sum_[1] + t2].imag * c[0][c[1] + k]
            odd_re += diff[0][diff[1] + t2].real * sn[0][sn[1] + k]
            odd_im += diff[0][diff[1] + t2].imag * sn[0][sn[1] + k]
        a[0][a[1] + u] = complex(even_re + odd_im, even_im - odd_re)
        a[0][a[1] + (R - u)] = complex(even_re - odd_im, even_im + odd_re)
    a[0][a[1]] = y0
def generic_stage(x, y, R, m, s, twiddles, c, sn, work):
    a = work
    sum_ = _padd(work, R)
    diff = _padd(sum_, (R + 1)//2)
    for p in range(m):
        w = _padd(twiddles, p * ((R - 1) & 0xffffffffffffffff))
        for q in range(s):
            for t in range(R):
                a[0][a[1] + t] = x[0][x[1] + (q + s * (p + t * m))]
            generic_butterfly(a, R, c, sn, sum_, diff)
            y[0][y[1] + (q + s * R * p)] = a[0][a[1]]
            for u in range(1, R):
                y[0][y[1] + (q + s * (R * p + u))] = a[0][a[1] + u] if p == 0 else mul(a[0][a[1] + u], w[0][w[1] + (u - 1)])
class smooth_fft():
    def __init__(self):
        self.m_n = 0
        self.m_radices = []
        self.m_offsets = []
        self.m_twiddles = []
        self.m_cos = []
        self.m_sin = []
        self.m_trig_offsets = []
        self.m_generic_work = 0
    def init(self):
        self.m_n = 0
        self.m_radices = []
        self.m_offsets = []
        self.m_twiddles = []
        self.m_cos = []
        self.m_sin = []
        self.m_trig_offsets = []
        self.m_generic_work = 0
        return self
    def init_2(self, n):
        self.m_n = n
        self.m_radices = []
        self.m_offsets = []
        self.m_twiddles = []
        self.m_cos = []
        self.m_sin = []
        self.m_trig_offsets = []
        self.m_generic_work = 0
        roots = [0j]*n
        k = 0
        while 2 * k <= n:
            roots[k] = _conj(cis_pi(2 * k, n))
            if k != 0 and 2 * k != n:
                roots[n - k] = _conj(roots[k])
            k += 1
        f = prime_factors(n)
        twos = _count((f, 0), (f, len(f)), 2) & 0xffffffffffffffff
        for i in range(twos//2):
            self.m_radices.append(4)
        if twos % 2 != 0:
            self.m_radices.append(2)
        for p in f:
            if p != 2:
                self.m_radices.append(p)
        s = 1
        for R in self.m_radices:
            m = n//(s * R)
            self.m_offsets.append(len(self.m_twiddles))
            for p2 in range(m):
                for u in range(1, R):
                    self.m_twiddles.append(roots[p2 * u * s])
            s = s * R
        i2 = 0
        while i2 < len(self.m_radices):
            R2 = self.m_radices[i2]
            offset = 0
            if R2 % 2 != 0:
                earlier = _find((self.m_radices, 0), _padd((self.m_radices, 0), _s64(i2)), R2)
                if earlier[1] != _padd((self.m_radices, 0), _s64(i2))[1]:
                    offset = self.m_trig_offsets[earlier[1] - (self.m_radices, 0)[1]]
                else:
                    offset = len(self.m_cos)
                    for k2 in range(R2):
                        z = cis_pi(2 * k2, R2)
                        self.m_cos.append(z.real)
                        self.m_sin.append(z.imag)
                if R2 > 7:
                    self.m_generic_work = max(self.m_generic_work, 2 * R2 + 2)
            self.m_trig_offsets.append(offset)
            i2 += 1
        return self
    def size(self):
        return self.m_n
    def scratch_size(self):
        return 0 if not self.m_radices else self.m_n + self.m_generic_work
    def execute(self, data, scratch):
        if not self.m_radices:
            return
        x = data
        y = scratch
        s = 1
        i = 0
        while i < len(self.m_radices):
            R = self.m_radices[i]
            self.stage(i, x, y, R, self.m_n//(s * R), s, _padd(scratch, self.m_n))
            x, y = y, x
            s = s * R
            i += 1
        if not _peq(x, data):
            _copy(x, _padd(x, self.m_n), data)
    def execute_2(self, in_, out, scratch):
        stages = len(self.m_radices)
        if stages == 0:
            _copy(in_, _padd(in_, self.m_n), out)
            return
        x = in_
        s = 1
        for i in range(stages):
            R = self.m_radices[i]
            y = out if ((((stages - 1) & 0xffffffffffffffff) - i) & 0xffffffffffffffff) % 2 == 0 else scratch
            self.stage(i, x, y, R, self.m_n//(s * R), s, _padd(scratch, self.m_n))
            x = y
            s = s * R
    def stage(self, i, x, y, R, m, s, work):
        w = _padd((self.m_twiddles, 0), self.m_offsets[i])
        c = _padd((self.m_cos, 0), self.m_trig_offsets[i])
        sn = _padd((self.m_sin, 0), self.m_trig_offsets[i])
        if R == 2:
            stockham_stage(x, y, m, s, w, c, sn)
        elif R == 3:
            stockham_stage_2(x, y, m, s, w, c, sn)
        elif R == 4:
            stockham_stage_3(x, y, m, s, w, c, sn)
        elif R == 5:
            stockham_stage_4(x, y, m, s, w, c, sn)
        elif R == 7:
            stockham_stage_5(x, y, m, s, w, c, sn)
        elif R == 11:
            stockham_stage_6(x, y, m, s, w, c, sn)
        elif R == 13:
            stockham_stage_7(x, y, m, s, w, c, sn)
        else:
            generic_stage(x, y, R, m, s, w, c, sn, work)
def container_size(v):
    return len(v)
class fft():
    def __init__(self):
        self.m_n = 0
        self.m_plan = smooth_fft()
        self.m_chirp = []
        self.m_kernel = []
        self.m_work = []
    def init(self, n):
        self.m_n = n
        self.m_plan = smooth_fft().init()
        self.m_chirp = []
        self.m_kernel = []
        self.m_work = []
        if n == 0:
            raise _domain_error('The length of the transform must be positive.')
        if is_smooth(n):
            self.m_plan = smooth_fft().init_2(n)
            _resize(self.m_work, self.m_plan.scratch_size(), lambda: 0j)
        else:
            self.m_plan = smooth_fft().init_2(convolution_length((2 * n - 1) & 0xffffffffffffffff))
            _resize(self.m_work, self.m_plan.size() + self.m_plan.scratch_size(), lambda: 0j)
            self.build_chirp()
        return self
    def transform(self, v):
        x = self.data_of(v)
        self.forward(x, x)
    def inverse_transform(self, v):
        x = self.data_of(v)
        self.inverse(x, x)
    def data_of(self, v):
        if container_size(v) != self.m_n:
            raise _domain_error('The length of the data does not match the length of the transform.')
        return (v, 0)
    def build_chirp(self):
        len_ = self.m_plan.size()
        _resize(self.m_chirp, self.m_n, lambda: 0j)
        two_n = 2 * self.m_n
        r = 0
        j = 0
        while j < self.m_n:
            self.m_chirp[j] = conj_3(cis_pi(r, self.m_n))
            r = (r + (2 * j + 1) % two_n) % two_n
            j += 1
        b = [complex(0.0)]*len_
        j2 = 0
        while j2 < self.m_n:
            b[j2] = conj_3(self.m_chirp[j2])
            if j2 != 0:
                b[len_ - j2] = b[j2]
            j2 += 1
        self.m_plan.execute((b, 0), _padd((self.m_work, 0), len_))
        m = float(len_)
        for k in range(len_):
            b[k] = complex(_div(b[k].real, m), _div(b[k].imag, m))
        self.m_kernel = b
    def forward(self, in_, out):
        if not self.m_chirp:
            if _peq(in_, out):
                self.m_plan.execute(out, (self.m_work, 0))
            else:
                self.m_plan.execute_2(in_, out, (self.m_work, 0))
            return
        m = self.m_plan.size()
        a = (self.m_work, 0)
        scratch = _padd(a, m)
        j = 0
        while j < self.m_n:
            a[0][a[1] + j] = mul(in_[0][in_[1] + j], self.m_chirp[j])
            j += 1
        _fill(_padd(a, self.m_n), _padd(a, m), complex(0.0))
        self.m_plan.execute(a, scratch)
        for k in range(m):
            a[0][a[1] + k] = mul_conj(a[0][a[1] + k], self.m_kernel[k])
        self.m_plan.execute(a, scratch)
        k2 = 0
        while k2 < self.m_n:
            out[0][out[1] + k2] = mul(conj_3(a[0][a[1] + k2]), self.m_chirp[k2])
            k2 += 1
    def inverse(self, in_, out):
        j = 0
        while j < self.m_n:
            out[0][out[1] + j] = conj_3(in_[0][in_[1] + j])
            j += 1
        self.forward(out, out)
        n = float(self.m_n)
        j2 = 0
        while j2 < self.m_n:
            out[0][out[1] + j2] = complex(_div(out[0][out[1] + j2].real, n), _div(-(out[0][out[1] + j2].imag), n))
            j2 += 1
class real_fft():
    def __init__(self):
        self.m_n = 0
        self.m_fft = fft()
        self.m_twiddles = []
        self.m_z = []
    def init(self, n):
        self.m_n = n
        self.m_fft = fft().init(n//2 if n % 2 == 0 and n > 0 else n)
        self.m_twiddles = []
        self.m_z = []
        if n % 2 != 0:
            _resize(self.m_z, n, lambda: 0j)
        else:
            _resize(self.m_twiddles, n//2 + 1, lambda: 0j)
            for k in range(0, n//2 + 1):
                self.m_twiddles[k] = conj_3(cis_pi(2 * k, n))
        return self
    def transform(self, input, output):
        if container_size(input) != self.m_n:
            raise _domain_error('The length of the input does not match the length of the transform.')
        if container_size(output) != self.m_n//2 + 1:
            raise _domain_error('The output must hold n/2 + 1 values.')
        out = (output, 0)
        if self.m_n % 2 != 0:
            z = (self.m_z, 0)
            j = 0
            while j < self.m_n:
                z[0][z[1] + j] = complex(input[j])
                j += 1
            self.m_fft.forward(z, z)
            _copy(z, _padd(z, self.m_n//2 + 1), out)
            return
        h = self.m_n//2
        for j2 in range(h):
            out[0][out[1] + j2] = complex(input[2 * j2], input[2 * j2 + 1])
        self.m_fft.forward(out, out)
        z0 = out[0][out[1]]
        out[0][out[1]] = self.combine(z0, z0, 0)
        out[0][out[1] + h] = self.combine(z0, z0, h)
        k = 1
        while 2 * k < h:
            zk = out[0][out[1] + k]
            zh = out[0][out[1] + (h - k)]
            out[0][out[1] + k] = self.combine(zk, zh, k)
            out[0][out[1] + (h - k)] = self.combine(zh, zk, (h - k) & 0xffffffffffffffff)
            k += 1
        if h % 2 == 0:
            out[0][out[1] + (h//2)] = self.combine(out[0][out[1] + (h//2)], out[0][out[1] + (h//2)], h//2)
    def combine(self, zk, zh, k):
        zc = conj_3(zh)
        e = complex((zk.real + zc.real)/2.0, (zk.imag + zc.imag)/2.0)
        d = complex((zk.real - zc.real)/2.0, (zk.imag - zc.imag)/2.0)
        o = complex(d.imag, -d.real)
        t = mul(self.m_twiddles[k], o)
        return complex(e.real + t.real, e.imag + t.imag)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.cos_pi import cos_pi_2
from ..special_functions.sin_pi import sin_pi_2
