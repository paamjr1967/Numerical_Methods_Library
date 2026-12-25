"""ellint_rd

Copyright (c) 2006 Xiaogang Zhang, 2015 John Maddock.
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_rd.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_rd_imp(x, y, z):
    function = 'boost::math::ellint_rd<%1%>(%1%,%1%,%1%)'
    if x < 0.0:
        return _raise_domain_error(function, 'Argument x must be >= 0, but got %1%', x)
    if y < 0.0:
        return _raise_domain_error(function, 'Argument y must be >= 0, but got %1%', y)
    if z <= 0.0:
        return _raise_domain_error(function, 'Argument z must be > 0, but got %1%', z)
    if x + y == 0.0:
        return _raise_domain_error(function, 'At most one argument can be zero, but got, x + y = %1%', x + y)
    if x == z:
        x, y = y, x
    if y == z:
        if x == y:
            return _div(1.0, x * _sqrt(x))
        if x == 0.0:
            return _div(9.42477796076938, 4.0 * y * _sqrt(y))
        if _div(max(x, y), min(x, y)) > 1.3:
            return _div(3.0 * (ellint_rc_imp(x, y) - _div(_sqrt(x), y)), 2.0 * (y - x))
    if x == y:
        if _div(max(x, z), min(x, z)) > 1.3:
            return _div(3.0 * (ellint_rc_imp(z, x) - _div(1.0, _sqrt(z))), z - x)
    if y == 0.0:
        x, y = y, x
    if x == 0.0:
        xn = _sqrt(y)
        yn = _sqrt(z)
        x0 = xn
        y0 = yn
        sum_ = 0.0
        sum_pow = 0.25
        while abs(xn - yn) >= 4.0233135223388675e-08 * abs(xn):
            t = _sqrt(xn * yn)
            xn = (xn + yn)/2.0
            yn = t
            sum_pow *= 2.0
            temp = xn - yn
            sum_ += sum_pow * temp * temp
        RF = _div(3.141592653589793, xn + yn)
        pt = _div(x0 + 3.0 * y0, 4.0 * z * (x0 + y0))
        pt -= _div(sum_, z * (y - z))
        return pt * RF * 3.0
    xn2 = x
    yn2 = y
    zn = z
    An = (x + y + 3.0 * z)/5.0
    A0 = An
    Q = _pow(5.551115123125783e-17, -0.125) * max(max(An - x, An - y), An - z) * 1.2000000476837158
    lambda_ = 0.0
    rx = 0.0
    ry = 0.0
    rz = 0.0
    k = 0
    fn = 1.0
    RD_sum = 0.0
    while k < 1000000:
        rx = _sqrt(xn2)
        ry = _sqrt(yn2)
        rz = _sqrt(zn)
        lambda_ = rx * ry + rx * rz + ry * rz
        RD_sum += _div(fn, rz * (zn + lambda_))
        An = (An + lambda_)/4.0
        xn2 = (xn2 + lambda_)/4.0
        yn2 = (yn2 + lambda_)/4.0
        zn = (zn + lambda_)/4.0
        fn = fn/4.0
        Q = Q/4.0
        if Q < An:
            break
        k += 1
    check_series_iterations(function, k)
    X = _div(fn * (A0 - x), An)
    Y = _div(fn * (A0 - y), An)
    Z = (-(X + Y))/3.0
    E2 = X * Y - 6.0 * Z * Z
    E3 = (3.0 * X * Y - 8.0 * Z * Z) * Z
    E4 = 3.0 * (X * Y - Z * Z) * Z * Z
    E5 = X * Y * Z * Z * Z
    result = fn * _pow(An, -1.5) * (1.0 - (3.0 * E2)/14.0 + E3/6.0 + (9.0 * E2 * E2)/88.0 - (3.0 * E4)/22.0 - (9.0 * E2 * E3)/52.0 + (3.0 * E5)/26.0 - (E2 * E2 * E2)/16.0 + (3.0 * E3 * E3)/40.0 + (3.0 * E2 * E4)/20.0 + (45.0 * E2 * E2 * E3)/272.0 - (9.0 * (E3 * E4 + E2 * E5))/68.0)
    result += 3.0 * RD_sum
    return result
def ellint_rd(x, y, z):
    return checked_narrowing_cast(ellint_rd_imp(x, y, z), 'boost::math::ellint_rd<%1%>(%1%,%1%,%1%)')
def ellint_rd_2(x, y, z):
    return ellint_rd(x, y, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.ellint_rc import ellint_rc_imp
