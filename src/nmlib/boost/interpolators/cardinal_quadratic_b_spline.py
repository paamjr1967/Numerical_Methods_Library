"""cardinal_quadratic_b_spline

Copyright Nick Thompson, 2019

Translated from boost/math/interpolators/cardinal_quadratic_b_spline.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class cardinal_quadratic_b_spline():
    _shared = ('impl_',)
    def __init__(self, y, t0, h, left_endpoint_derivative, right_endpoint_derivative):
        t0 = [t0]
        h = [h]
        left_endpoint_derivative = [left_endpoint_derivative]
        right_endpoint_derivative = [right_endpoint_derivative]
        self.impl_ = cardinal_quadratic_b_spline_detail().init((y, 0), len(y), t0[0], h[0], left_endpoint_derivative[0], right_endpoint_derivative[0])
    def __call__(self, t):
        return self.impl_(t)
    def prime(self, t):
        return self.impl_.prime(t)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.cardinal_quadratic_b_spline_detail import cardinal_quadratic_b_spline_detail
