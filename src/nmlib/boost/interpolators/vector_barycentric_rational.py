"""vector_barycentric_rational

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/vector_barycentric_rational.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class vector_barycentric_rational():
    _shared = ('m_imp',)
    def eval_with_prime(self, x, dxdt, t):
        self.m_imp.eval_with_prime(x, dxdt, t)
        return
    def __init__(self, times, points, approximation_order):
        approximation_order = [approximation_order]
        self.m_imp = vector_barycentric_rational_imp().init(times, points, approximation_order[0])
        return

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.vector_barycentric_rational_detail import vector_barycentric_rational_imp
