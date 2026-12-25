"""rsqrt

(C) Copyright Nick Thompson 2020.

Translated from boost/math/special_functions/rsqrt.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def rsqrt(x):
    return _div(1.0, _sqrt(x))
