"""cardinal_trigonometric_detail

(C) Copyright Nick Thompson 2019.

Translated from boost/math/interpolators/detail/cardinal_trigonometric_detail.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class cardinal_trigonometric_detail():
    def __init__(self):
        self.m_t0 = 0.0
        self.m_h = 0.0
        self.m_T = 0.0
        self.m_gamma = []
    def init(self, v, t0, h):
        self.m_t0 = t0
        self.m_h = h
        self.m_gamma = []
        self.m_T = 0.0
        length = len(v)
        if length == 0:
            raise _logic_error('At least one sample is required.')
        if h <= 0.0:
            raise _logic_error('The step size must be > 0')
        self.m_T = self.m_h * float(length)
        _resize(self.m_gamma, length//2 + 1, lambda: 0j)
        fft = real_fft().init(length)
        fft.transform(v, self.m_gamma)
        denom = float(length)
        _t1 = self.m_gamma
        for _t2 in range(len(_t1)):
            g = (_t1, _t2)
            g[0][g[1]] = complex(_div(g[0][g[1]].real, denom), _div(g[0][g[1]].imag, denom))
        self.m_gamma[0] = complex(self.m_gamma[0].real)
        if length % 2 == 0:
            self.m_gamma[-1] = complex((self.m_gamma[-1].real)/2.0, self.m_gamma[-1].imag)
        return self
    def __call__(self, t):
        s = self.m_gamma[0].real
        x = _div(6.283185307179586 * (t - self.m_t0), self.m_T)
        z0 = _cos(x)
        z1 = _sin(x)
        b0 = 0.0
        b1 = 0.0
        k = (len(self.m_gamma) - 1) & 0xffffffffffffffff
        while k >= 1:
            u0 = b0 * z0 - b1 * z1
            u1 = b0 * z1 + b1 * z0
            b0 = self.m_gamma[k].real + u0
            b1 = self.m_gamma[k].imag + u1
            k = (k - 1) & 0xffffffffffffffff
        s += 2.0 * (b0 * z0 - b1 * z1)
        return s
    def prime(self, t):
        x = _div(6.283185307179586 * (t - self.m_t0), self.m_T)
        z0 = _cos(x)
        z1 = _sin(x)
        b0 = 0.0
        b1 = 0.0
        k = (len(self.m_gamma) - 1) & 0xffffffffffffffff
        while k >= 1:
            u0 = b0 * z0 - b1 * z1
            u1 = b0 * z1 + b1 * z0
            b0 = float(k) * self.m_gamma[k].real + u0
            b1 = float(k) * self.m_gamma[k].imag + u1
            k = (k - 1) & 0xffffffffffffffff
        return _div(-12.566370614359172 * (b1 * z0 + b0 * z1), self.m_T)

# names of other modules; imported last because the modules refer to each other
from ...tools.fft import real_fft
