"""barycentric_rational

Copyright Nick Thompson, 2017

Translated from boost/math/interpolators/barycentric_rational.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class barycentric_rational():
    _shared = ('m_imp',)
    def __init__(self, x, y, n, approximation_order):
        approximation_order = [approximation_order]
        self.m_imp = barycentric_rational_imp().init(x, _padd(x, n), y, approximation_order[0])
        return
    def __call__(self, x):
        return self.m_imp(x)
    def prime(self, x):
        return self.m_imp.prime(x)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.barycentric_rational_detail import barycentric_rational_imp
