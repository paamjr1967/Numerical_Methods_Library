"""cubic_hermite

Copyright Nick Thompson, 2020

Translated from boost/math/interpolators/cubic_hermite.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class cubic_hermite():
    _shared = ('impl_',)
    def __init__(self, x, y, dydx):
        self.impl_ = cubic_hermite_detail().init(x, y, dydx)
    def __call__(self, x):
        return self.impl_(x)
    def prime(self, x):
        return self.impl_.prime(x)

# names of other modules; imported last because the modules refer to each other
from ..interpolators.detail.cubic_hermite_detail import cubic_hermite_detail
