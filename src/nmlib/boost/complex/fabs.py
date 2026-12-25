"""fabs

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/fabs.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def fabs(z):
    return hypot(z.real, z.imag)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.hypot import hypot
