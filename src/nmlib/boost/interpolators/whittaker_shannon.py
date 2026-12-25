"""whittaker_shannon

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/whittaker_shannon.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class whittaker_shannon():
    _shared = ('m_impl',)
    def __init__(self, y, t0, h):
        self.m_impl = whittaker_shannon_detail().init(y, t0, h)
    def __call__(self, t):
        return self.m_impl(t)
    def prime(self, t):
        return self.m_impl.prime(t)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.whittaker_shannon_detail import whittaker_shannon_detail
