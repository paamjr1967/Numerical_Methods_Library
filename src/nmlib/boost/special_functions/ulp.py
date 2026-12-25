"""ulp

(C) Copyright John Maddock 2015.

Translated from boost/math/special_functions/ulp.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _fpclassify

_function_82 = None
def function_82():
    global _function_82
    if _function_82 is None:
        _function_82 = 'ulp<%1%>(%1%)'
    return _function_82
def ulp_imp(val):
    expon = [0]
    fpclass = _fpclassify(val)
    if fpclass == 0:
        return _raise_domain_error(function_82(), 'Argument must be finite, but got %1%', val)
    elif fpclass == 1 or abs(val) >= 1.7976931348623157e+308:
        return float(-1 if val < 0.0 else 1) * _raise_overflow_error(function_82(), None)
    elif fpclass == 2:
        return get_smallest_value_2()
    _frexp(abs(val), (expon, 0))
    diff = _ldexp(1.0, expon[0] - 53)
    if diff == 0.0:
        diff = get_smallest_value_2()
    return diff
def ulp(val):
    return ulp_imp(val)
def ulp_2(val):
    return ulp(val)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.next import get_smallest_value_2
