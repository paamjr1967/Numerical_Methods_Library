"""cardinal_cubic_b_spline

Copyright Nick Thompson, 2017

Translated from boost/math/interpolators/cardinal_cubic_b_spline.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class cardinal_cubic_b_spline():
    _shared = ('m_imp',)
    def __init__(self, f, length, left_endpoint, step_size, left_endpoint_derivative, right_endpoint_derivative):
        left_endpoint = [left_endpoint]
        step_size = [step_size]
        left_endpoint_derivative = [left_endpoint_derivative]
        right_endpoint_derivative = [right_endpoint_derivative]
        self.m_imp = cardinal_cubic_b_spline_imp().init(f, _padd(f, length), left_endpoint[0], step_size[0], left_endpoint_derivative[0], right_endpoint_derivative[0])
    def __call__(self, x):
        return self.m_imp(x)
    def prime(self, x):
        return self.m_imp.prime(x)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.cardinal_cubic_b_spline_detail import cardinal_cubic_b_spline_imp
