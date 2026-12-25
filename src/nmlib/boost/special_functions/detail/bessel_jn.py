"""bessel_jn

Copyright (c) 2006 Xiaogang Zhang

Translated from boost/math/special_functions/detail/bessel_jn.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def bessel_jn(n, x):
    value = 0.0
    factor = 0.0
    current = 0.0
    prev = 0.0
    next_ = 0.0
    if n < 0:
        factor = float(-1 if (n & 1) != 0 else 1)
        n = -n
    else:
        factor = 1.0
    if x < 0.0:
        factor *= float(-1 if (n & 1) != 0 else 1)
        x = -x
    if asymptotic_bessel_large_x_limit_2(float(n), x):
        return factor * asymptotic_bessel_j_large_x_2(float(n), x)
    if n == 0:
        return factor * bessel_j0(x)
    if n == 1:
        return factor * bessel_j1(x)
    if x == 0.0:
        return 0.0
    scale = 1.0
    if float(n) < abs(x):
        prev = bessel_j0(x)
        current = bessel_j1(x)
        check_series_iterations('boost::math::bessel_j_n<%1%>(%1%,%1%)', n & 0xffffffff)
        for k in range(1, n):
            value = _div(float(2 * k) * current, x) - prev
            prev = current
            current = value
    else:
        if x < 5.0 or float(n) > (x * x)/4.0:
            return factor * bessel_j_small_z_series(float(n), x)
        fn = [0.0]
        s = [0]
        CF1_jy(float(n), x, (fn, 0), (s, 0))
        prev = fn[0]
        current = 1.0
        check_series_iterations('boost::math::bessel_j_n<%1%>(%1%,%1%)', n & 0xffffffff)
        for k2 in range(n, 0, -1):
            fact = _div(float(2 * k2), x)
            if abs(fact) > 1.0 and _div(1.7976931348623157e+308 - abs(prev), abs(fact)) < abs(current):
                prev = _div(prev, current)
                scale = _div(scale, current)
                current = 1.0
            next_ = fact * current - prev
            prev = current
            current = next_
        value = _div(bessel_j0(x), current) if abs(current) > abs(prev) else _div(bessel_j1(x), prev)
        scale = _div(1.0, scale)
    value *= factor
    if 1.7976931348623157e+308 * scale < abs(value):
        return _raise_overflow_error('boost::math::bessel_jn<%1%>(%1%,%1%)', None)
    return _div(value, scale)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.detail.bessel_j0 import bessel_j0
from ...special_functions.detail.bessel_j1 import bessel_j1
from ...special_functions.detail.bessel_jy import CF1_jy
from ...special_functions.detail.bessel_jy_asym import asymptotic_bessel_j_large_x_2, asymptotic_bessel_large_x_limit_2
from ...special_functions.detail.bessel_jy_series import bessel_j_small_z_series
