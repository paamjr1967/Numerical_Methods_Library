"""septic_hermite

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/septic_hermite.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class septic_hermite():
    _shared = ('impl_',)
    def __init__(self, x, y, dydx, d2ydx2, d3ydx3):
        self.impl_ = septic_hermite_detail().init(x, y, dydx, d2ydx2, d3ydx3)
    def __call__(self, x):
        return self.impl_(x)
    def prime(self, x):
        return self.impl_.prime(x)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.septic_hermite_detail import septic_hermite_detail
