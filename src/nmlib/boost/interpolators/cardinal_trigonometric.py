"""cardinal_trigonometric

(C) Copyright Nick Thompson 2019.

Translated from boost/math/interpolators/cardinal_trigonometric.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class cardinal_trigonometric():
    _shared = ('m_impl',)
    def __init__(self, v, t0, h):
        t0 = [t0]
        h = [h]
        self.m_impl = None
        self.m_impl = cardinal_trigonometric_detail().init(v, t0[0], h[0])
    def __call__(self, t):
        return self.m_impl(t)
    def prime(self, t):
        return self.m_impl.prime(t)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.cardinal_trigonometric_detail import cardinal_trigonometric_detail
