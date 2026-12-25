"""acosh

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/acosh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan, _signbit

def acosh(z):
    result = acos(z)
    if not _isnan(result.imag) and _signbit(result.imag) != 0:
        return mult_i(result)
    return mult_minus_i(result)

# names of other modules; imported last because the modules refer to each other
from ..complex.acos import acos
from ..complex.details import mult_i, mult_minus_i
