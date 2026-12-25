"""sqrt1pm1

(C) Copyright John Maddock 2006.

Translated from boost/math/special_functions/sqrt1pm1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def sqrt1pm1(val):
    if abs(val) > 0.75:
        return _sqrt(1.0 + val) - 1.0
    return expm1(log1p(val)/2.0)
def sqrt1pm1_2(val):
    return sqrt1pm1(val)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.expm1 import expm1
from ..special_functions.log1p import log1p
