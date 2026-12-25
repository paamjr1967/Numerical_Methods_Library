"""round

Copyright John Maddock 2007.
Copyright Matt Borland 2023.

Translated from boost/math/special_functions/round.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _ldexp

def round_(v):
    if not _isfinite(v):
        return _raise_rounding_error('boost::math::round<%1%>(%1%)', None, v, v)
    if -0.5 < v and v < 0.5:
        return 0.0
    if v > 0.0:
        c = _ceil(v)
        return c - 1.0 if 0.5 < c - v else c
    f = _floor(v)
    return f + 1.0 if 0.5 < v - f else f
def round__2(v):
    return round_(v)
def round__3(v):
    return round__2(v)
def iround(v):
    r = round__2(v)
    max_val = _ldexp(1.0, 31)
    if r >= 2147483648.0 or r < -2147483648.0:
        return _raise_rounding_error('boost::math::iround<%1%>(%1%)', None, v, 0)
    return _i32(r)
def iround_2(v):
    return iround(v)
def llround(v):
    r = round__2(v)
    max_val = _ldexp(1.0, 63)
    if r >= 9.223372036854776e+18 or r < -9.223372036854776e+18:
        return _raise_rounding_error('boost::math::llround<%1%>(%1%)', None, v, 0)
    return _i64(r)
