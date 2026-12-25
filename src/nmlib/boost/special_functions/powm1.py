"""powm1

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/powm1.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf, _isnan, _signbit

def powm1_imp(x, y):
    function = 'boost::math::powm1<%1%>(%1%, %1%)'
    if abs(y * (x - 1.0)) < 0.5 or abs(y) < 0.2:
        l = y * _log(x)
        if l < 0.5:
            return expm1(l)
        if l > log_max_value():
            return _raise_overflow_error(function, None)
    result = _pow(x, y) - 1.0
    if _isinf(result):
        return -_raise_overflow_error(function, None) if result < 0.0 else _raise_overflow_error(function, None)
    if _isnan(result):
        return _raise_domain_error(function, 'Result of pow is complex or undefined', x)
    return result
def powm1_imp_dispatch(x, y):
    if _signbit(x) != 0:
        function = 'boost::math::powm1<%1%>(%1%, %1%)'
        if trunc_5(y) != y:
            return _raise_domain_error(function, 'For non-integral exponent, expected base > 0 but got %1%', x)
        if trunc_5(y/2.0) == y/2.0:
            return powm1_imp(-x, y)
    return powm1_imp(x, y)
def powm1(a, z):
    return powm1_imp_dispatch(a, z)
def powm1_2(a, z):
    return powm1_imp_dispatch(a, z)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.expm1 import expm1
from ..special_functions.trunc import trunc_5
from ..tools.precision import log_max_value
