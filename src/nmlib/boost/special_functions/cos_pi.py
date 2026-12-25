"""cos_pi

Copyright (c) 2007 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/cos_pi.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def cos_pi_imp(x):
    invert = False
    if abs(x) < 0.25:
        return _cos(3.141592653589793 * x)
    if x < 0.0:
        x = -x
    rem = _floor(x)
    if abs(_floor(rem/2.0) * 2.0 - rem) > 2.220446049250313e-16:
        invert = not invert
    rem = x - rem
    if rem > 0.5:
        rem = 1.0 - rem
        invert = not invert
    if rem == 0.5:
        return 0.0
    if rem > 0.25:
        rem = 0.5 - rem
        rem = _sin(3.141592653589793 * rem)
    else:
        rem = _cos(3.141592653589793 * rem)
    return -rem if invert else rem
def cos_pi(x):
    return checked_narrowing_cast_3(cos_pi_imp(x), 'cos_pi')
def cos_pi_2(x):
    return cos_pi(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast_3
