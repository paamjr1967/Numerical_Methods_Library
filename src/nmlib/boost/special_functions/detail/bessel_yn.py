"""bessel_yn

Copyright (c) 2006 Xiaogang Zhang

Translated from boost/math/special_functions/detail/bessel_yn.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _sign

def bessel_yn(n, x):
    value = 0.0
    factor = 0.0
    current = 0.0
    prev = 0.0
    function = 'boost::math::bessel_yn<%1%>(%1%,%1%)'
    if x == 0.0 and n == 0:
        return -_raise_overflow_error(function, None)
    if x <= 0.0:
        return _raise_domain_error(function, 'Got x = %1%, but x must be > 0, complex result not supported.', x)
    if n < 0:
        factor = float(-1 if (n & 1) != 0 else 1)
        n = -n
    else:
        factor = 1.0
    if x < 2.220446049250313e-16:
        scale = [1.0]
        value = bessel_yn_small_z(n, x, (scale, 0))
        if 1.7976931348623157e+308 * abs(scale[0]) < abs(value):
            return float(_sign(scale[0]) * _sign(value)) * _raise_overflow_error(function, None)
        value = _div(factor * value, scale[0])
    elif asymptotic_bessel_large_x_limit(n, x):
        value = factor * asymptotic_bessel_y_large_x_2(float(abs(n)), x)
    elif n == 0:
        value = bessel_y0(x)
    elif n == 1:
        value = factor * bessel_y1(x)
    else:
        prev = bessel_y0(x)
        current = bessel_y1(x)
        k = 1
        check_series_iterations('boost::math::bessel_y_n<%1%>(%1%,%1%)', n & 0xffffffffffffffff)
        mult = _div(float(2 * k), x)
        value = mult * current - prev
        prev = current
        current = value
        k += 1
        if mult > 1.0 and abs(current) > 1.0:
            prev = _div(prev, current)
            factor = _div(factor, current)
            value = _div(value, current)
            current = 1.0
        while k < n:
            mult = _div(float(2 * k), x)
            value = mult * current - prev
            prev = current
            current = value
            k += 1
        if abs(1.7976931348623157e+308 * factor) < abs(value):
            return float(_sign(value) * _sign(factor)) * _raise_overflow_error(function, None)
        value = _div(value, factor)
    return value

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.detail.bessel_jy_asym import asymptotic_bessel_large_x_limit, asymptotic_bessel_y_large_x_2
from ...special_functions.detail.bessel_jy_series import bessel_yn_small_z
from ...special_functions.detail.bessel_y0 import bessel_y0
from ...special_functions.detail.bessel_y1 import bessel_y1
