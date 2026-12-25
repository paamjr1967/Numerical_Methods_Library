"""sin_pi

Copyright (c) 2007 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/sin_pi.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def sin_pi_imp(x):
    if x < 0.5:
        return _sin(3.141592653589793 * x)
    invert = False
    if x < 1.0:
        invert = True
        x = -x
    else:
        invert = False
    rem = _floor(x)
    if abs(_floor(rem/2.0) * 2.0 - rem) > 2.220446049250313e-16:
        invert = not invert
    rem = x - rem
    if rem > 0.5:
        rem = 1.0 - rem
    if rem == 0.5:
        return float(-1 if invert else 1)
    rem = _sin(3.141592653589793 * rem)
    return -rem if invert else rem
def sin_pi_dispatch(x):
    if x < 0.0:
        return -sin_pi_imp(-x)
    return sin_pi_imp(x)
def sin_pi(x):
    return checked_narrowing_cast_3(sin_pi_dispatch(x), 'sin_pi')
def sin_pi_2(x):
    return sin_pi(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast_3
