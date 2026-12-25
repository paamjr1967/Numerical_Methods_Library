"""pow1p

(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/pow1p.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf, _isnan

def pow1p_imp(x, y):
    function = 'boost::math::pow1p<%1%>(%1%, %1%)'
    if abs(y) == 0.0:
        return 1.0
    if x == -1.0:
        if _isfinite(y) and y < 0.0:
            return _raise_domain_error(function, 'Division by 0', x)
        return _pow(0.0, y)
    if x == -2.0 and _isinf(y):
        return 1.0
    if x == 0.0:
        return 1.0
    if _isinf(y):
        if _isnan(x):
            return x
        base_exceeds_one = x > 0.0 or x < -2.0
        return abs(y) if int(base_exceeds_one) == int(y > 0.0) else 0.0
    if _isinf(x):
        return _pow(x, y)
    if _isnan(x):
        return x
    elif _isnan(y):
        return y
    if y == 1.0:
        return 1.0 + x
    if y == -1.0:
        return _div(1.0, 1.0 + x)
    if x < -1.0:
        return _pow(1.0 + x, y)
    s = 0.0
    t = 0.0
    if x < 0.0:
        s = 1.0 + x
        t = x - (s - 1.0)
        if t > 0.0:
            s = nextafter_2(s, 1.0)
            t = x - (s - 1.0)
    elif x < 1.0:
        s = 1.0 + x
        t = x - (s - 1.0)
        if t < 0.0:
            s = nextafter_2(s, 0.0)
            t = x - (s - 1.0)
    else:
        s = x + 1.0
        t = 1.0 - (s - x)
        if t < 0.0:
            s = nextafter_2(s, 0.0)
            t = 1.0 - (s - x)
    term1 = _pow(s, y)
    if (t == 0.0 or term1 == 0.0) or _isinf(term1):
        return term1
    u = _div(t, s)
    w = y * u
    if abs(w) <= 0.5:
        term2 = _exp(w)
        return term1 * term2
    r1 = _fma(-u, s, t)
    uu = _div(r1, s)
    vv = _fma(-0.5 * u, u, uu)
    r2 = _fma(y, u, -w)
    ww = _fma(y, vv, r2)
    ew = _exp(w)
    if ew == 0.0 or _isinf(ew):
        return ew
    term2_2 = ew * _exp(ww)
    return term1 * term2_2
def pow1p(x, y):
    return pow1p_imp(x, y)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.next import nextafter_2
