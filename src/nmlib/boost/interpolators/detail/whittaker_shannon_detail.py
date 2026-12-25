"""whittaker_shannon_detail

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/detail/whittaker_shannon_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class whittaker_shannon_detail():
    def __init__(self):
        self.m_y = []
        self.m_t0 = 0.0
        self.m_h = 0.0
    def init(self, y, t0, h):
        self.m_y = y
        self.m_t0 = t0
        self.m_h = h
        i = 1
        while i < len(self.m_y):
            self.m_y[i] = -self.m_y[i]
            i = i + 2
        return self
    def __call__(self, t):
        y = 0.0
        x = _div(t - self.m_t0, self.m_h)
        z = x
        it = (self.m_y, 0)
        end = (self.m_y, len(self.m_y))
        while it[1] != end[1]:
            y += _div((_t1 := (it, it := (it[0], it[1] + 1))[0])[0][_t1[1]], z)
            z -= 1.0
        if not _isfinite(y):
            i = _u64(_floor(x))
            if (i & 1) != 0:
                return -self.m_y[i]
            return self.m_y[i]
        return (y * sin_pi_2(x))/3.141592653589793
    def prime(self, t):
        x = _div(t - self.m_t0, self.m_h)
        if _ceil(x) == x:
            s = 0.0
            j = _i64(x)
            n = _s64(len(self.m_y))
            for i in range(n):
                if j - i != 0:
                    s += _div(self.m_y[i], float(j - i))
            if (j & 1) != 0:
                s = _div(s, -self.m_h)
            else:
                s = _div(s, self.m_h)
            return s
        z = x
        it = (self.m_y, 0)
        cospix = cos_pi_2(x)
        sinpix_div_pi = sin_pi_2(x)/3.141592653589793
        s2 = 0.0
        end = (self.m_y, len(self.m_y))
        while it[1] != end[1]:
            s2 += _div((_t1 := (it, it := (it[0], it[1] + 1))[0])[0][_t1[1]] * (z * cospix - sinpix_div_pi), z * z)
            z -= 1.0
        return _div(s2, self.m_h)

# names of other modules; imported last because the modules refer to each other
from ...special_functions.cos_pi import cos_pi_2
from ...special_functions.sin_pi import sin_pi_2
