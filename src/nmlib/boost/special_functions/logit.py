"""logit

Copyright Matt Borland 2025.

Translated from boost/math/special_functions/logit.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def logit(p):
    if p < 2.2250738585072014e-308:
        return -_raise_overflow_error('logit', 'sub-normals will overflow ln(x/(1-x))')
    promoted_p = p
    result = 0.0
    if p > 0.25:
        result = 2.0 * _atanh(2.0 * promoted_p - 1.0)
    else:
        result = _log(_div(promoted_p, 1.0 - promoted_p))
    return result
def logit_2(p):
    return logit(p)
