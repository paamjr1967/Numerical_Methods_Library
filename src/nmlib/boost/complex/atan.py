"""atan

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/atan.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def atan(x):
    if x.real == 0.0:
        if x.imag == 1.0:
            return complex(0.0, _inf)
        if x.imag == -1.0:
            return complex(0.0, -_inf)
    return mult_minus_i(atanh(mult_i(x)))

# names of other modules; imported last because the modules refer to each other
from ..complex.atanh import atanh
from ..complex.details import mult_i, mult_minus_i
