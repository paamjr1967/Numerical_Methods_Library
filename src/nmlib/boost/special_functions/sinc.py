"""sinc

(C) Copyright Hubert Holin 2001.

Translated from boost/math/special_functions/sinc.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

def sinc_pi_imp(x):
    if _isinf(x):
        return 0.0
    if abs(x) >= 0.00040283203125:
        return _div(_sin(x), x)
    return 1.0 - (x * x)/6.0
def sinc_pi(x):
    return sinc_pi_imp(x)
def sinc_pi_2(x):
    return sinc_pi_imp(x)
def sinc_pi_3(x):
    taylor_0_bound = 2.220446049250313e-16
    taylor_2_bound = 1.4901161193847656e-08
    taylor_n_bound = 0.0001220703125
    if abs(x) >= 0.0001220703125:
        return _cdiv(_csin(x), x)
    result = complex(1.0)
    if abs(x) >= 2.220446049250313e-16:
        x2 = x * x
        result = result - _cdiv(x2, 6.0)
        if abs(x) >= 1.4901161193847656e-08:
            result = result + _cdiv(x2 * x2, 120.0)
    return result
