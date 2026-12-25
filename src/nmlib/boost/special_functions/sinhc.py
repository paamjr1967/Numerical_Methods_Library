"""sinhc

(C) Copyright Hubert Holin 2001.

Translated from boost/math/special_functions/sinhc.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

_taylor_2_bound = None
def taylor_2_bound():
    global _taylor_2_bound
    if _taylor_2_bound is None:
        _taylor_2_bound = _sqrt(2.220446049250313e-16)
    return _taylor_2_bound
_taylor_n_bound = None
def taylor_n_bound():
    global _taylor_n_bound
    if _taylor_n_bound is None:
        _taylor_n_bound = _sqrt(taylor_2_bound())
    return _taylor_n_bound
def sinhc_pi_imp(x):
    if _isinf(x):
        return _raise_overflow_error('sinhc(%1%)', None)
    if abs(x) >= taylor_n_bound():
        return _div(_sinh(x), x)
    result = 1.0
    if abs(x) >= 2.220446049250313e-16:
        x2 = x * x
        result += x2/6.0
        if abs(x) >= taylor_2_bound():
            result += (x2 * x2)/120.0
    return result
def sinhc_pi(x):
    return checked_narrowing_cast(sinhc_pi_imp(x), 'sinhc(%1%)')
def sinhc_pi_2(x):
    return sinhc_pi(x)
def sinhc_pi_3(x):
    if abs(x) >= taylor_n_bound():
        return _cdiv(_csinh(x), x)
    result = complex(1.0)
    if abs(x) >= 2.220446049250313e-16:
        x2 = x * x
        result = result + _cdiv(x2, 6.0)
        if abs(x) >= taylor_2_bound():
            result = result + _cdiv(x2 * x2, 120.0)
    return result

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
