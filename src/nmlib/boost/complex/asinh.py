"""asinh

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/asinh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def asinh(x):
    return mult_i(asin(mult_minus_i(x)))

# names of other modules; imported last because the modules refer to each other
from ..complex.asin import asin
from ..complex.details import mult_i, mult_minus_i
