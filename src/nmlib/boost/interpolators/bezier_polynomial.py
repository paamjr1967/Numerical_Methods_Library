"""bezier_polynomial

Copyright Nick Thompson, 2021

Translated from boost/math/interpolators/bezier_polynomial.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class bezier_polynomial():
    _shared = ('m_imp',)
    def __init__(self, control_points):
        self.m_imp = bezier_polynomial_imp().init(control_points)
    def __call__(self, t):
        return self.m_imp(t)
    def prime(self, t):
        return self.m_imp.prime(t)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.bezier_polynomial_detail import bezier_polynomial_imp
