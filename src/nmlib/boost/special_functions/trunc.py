"""trunc

Copyright John Maddock 2007.
Copyright Matt Borland 2023.

Translated from boost/math/special_functions/trunc.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _ldexp

def trunc(v):
    if not _isfinite(v):
        return _raise_rounding_error('boost::math::trunc<%1%>(%1%)', None, v, v)
    return _floor(v) if v >= 0.0 else _ceil(v)
def trunc_2(v):
    if not _isfinite(v):
        return v
    return _floor(v) if v >= 0.0 else _ceil(v)
def trunc_3(v):
    return trunc(v)
def trunc_4(v):
    return trunc_2(v)
def trunc_5(v):
    return trunc_3(v)
def itrunc(v):
    r = trunc_3(v)
    max_val = _ldexp(1.0, 31)
    if r >= 2147483648.0 or r < -2147483648.0:
        return _raise_rounding_error('boost::math::itrunc<%1%>(%1%)', None, v, 0)
    return _i32(r)
def itrunc_2(v):
    r = trunc_4(v)
    max_val = _ldexp(1.0, 31)
    if r >= 2147483648.0 or r < -2147483648.0:
        return v
    return _i32(r)
def itrunc_3(v):
    return itrunc(v)
def ltrunc(v):
    r = trunc_3(v)
    max_val = _ldexp(1.0, 63)
    if r >= 9.223372036854776e+18 or r < -9.223372036854776e+18:
        return _raise_rounding_error('boost::math::ltrunc<%1%>(%1%)', None, v, 0)
    return _i64(r)
def ltrunc_2(v):
    return ltrunc(v)
def lltrunc(v):
    r = trunc_4(v)
    max_val = _ldexp(1.0, 63)
    if r >= 9.223372036854776e+18 or r < -9.223372036854776e+18:
        return v
    return _i64(r)
def lltrunc_2(v):
    r = trunc_3(v)
    max_val = _ldexp(1.0, 63)
    if r >= 9.223372036854776e+18 or r < -9.223372036854776e+18:
        return _raise_rounding_error('boost::math::lltrunc<%1%>(%1%)', None, v, 0)
    return _i64(r)
def lltrunc_3(v):
    return lltrunc_2(v)
