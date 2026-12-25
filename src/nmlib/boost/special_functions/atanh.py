"""atanh

(C) Copyright Hubert Holin 2001.
(C) Copyright John Maddock 2008.

Translated from boost/math/special_functions/atanh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

def atanh_imp(x):
    function = 'boost::math::atanh<%1%>(%1%)'
    if x < -1.0:
        return _raise_domain_error(function, 'atanh requires x >= -1, but got x = %1%.', x)
    if x > 1.0:
        return _raise_domain_error(function, 'atanh requires x <= 1, but got x = %1%.', x)
    if _isnan(x):
        return _raise_domain_error(function, 'atanh requires -1 <= x <= 1, but got x = %1%.', x)
    if x < -0.9999999999999998:
        return -_raise_overflow_error(function, None)
    if x > 0.9999999999999998:
        return _raise_overflow_error(function, None)
    if abs(x) >= 0.0001220703125:
        if abs(x) < 0.5:
            return (log1p(x) - log1p(-x))/2.0
        return _log(_div(1.0 + x, 1.0 - x))/2.0
    result = x
    if abs(x) >= 1.4901161193847656e-08:
        x3 = x * x * x
        result += x3/3.0
    return result
def atanh_2(x):
    return checked_narrowing_cast(atanh_imp(x), 'boost::math::atanh<%1%>(%1%)')
def atanh_3(x):
    return atanh_2(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.log1p import log1p
