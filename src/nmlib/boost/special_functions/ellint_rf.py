"""ellint_rf

Copyright (c) 2006 Xiaogang Zhang, 2015 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_rf.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_rf_imp(x, y, z):
    function = 'boost::math::ellint_rf<%1%>(%1%,%1%,%1%)'
    if (x < 0.0 or y < 0.0) or z < 0.0:
        return _raise_domain_error(function, 'domain error, all arguments must be non-negative, only sensible result is %1%.', _nan)
    if (x + y == 0.0 or y + z == 0.0) or z + x == 0.0:
        return _raise_domain_error(function, 'domain error, at most one argument can be zero, only sensible result is %1%.', _nan)
    if x == y:
        if x == z:
            return _div(1.0, _sqrt(x))
        if z == 0.0:
            return _div(3.141592653589793, 2.0 * _sqrt(x))
        return ellint_rc_imp(z, x)
    if x == z:
        if y == 0.0:
            return _div(3.141592653589793, 2.0 * _sqrt(x))
        return ellint_rc_imp(y, x)
    if y == z:
        if x == 0.0:
            return _div(3.141592653589793, 2.0 * _sqrt(y))
        return ellint_rc_imp(x, y)
    if x == 0.0:
        x, z = z, x
    elif y == 0.0:
        y, z = z, y
    if z == 0.0:
        xn = _sqrt(x)
        yn = _sqrt(y)
        while abs(xn - yn) >= 4.0233135223388675e-08 * abs(xn):
            t = _sqrt(xn * yn)
            xn = (xn + yn)/2.0
            yn = t
        return _div(3.141592653589793, xn + yn)
    xn2 = x
    yn2 = y
    zn = z
    An = (x + y + z)/3.0
    A0 = An
    Q = _pow(6.661338147750939e-16, -0.125) * max(max(abs(An - xn2), abs(An - yn2)), abs(An - zn))
    fn = 1.0
    k = 1
    while k < 1000000:
        root_x = _sqrt(xn2)
        root_y = _sqrt(yn2)
        root_z = _sqrt(zn)
        lambda_ = root_x * root_y + root_x * root_z + root_y * root_z
        An = (An + lambda_)/4.0
        xn2 = (xn2 + lambda_)/4.0
        yn2 = (yn2 + lambda_)/4.0
        zn = (zn + lambda_)/4.0
        Q = Q/4.0
        fn *= 4.0
        if Q < abs(An):
            break
        k += 1
    check_series_iterations(function, k)
    X = _div(A0 - x, An * fn)
    Y = _div(A0 - y, An * fn)
    Z = -X - Y
    E2 = X * Y - Z * Z
    E3 = X * Y * Z
    return _div(1.0 + E3 * (0.07142857142857142 + (3.0 * E3)/104.0) + E2 * (-0.1 + E2/24.0 - (3.0 * E3)/44.0 - (5.0 * E2 * E2)/208.0 + (E2 * E3)/16.0), _sqrt(An))
def ellint_rf(x, y, z):
    return checked_narrowing_cast(ellint_rf_imp(x, y, z), 'boost::math::ellint_rf<%1%>(%1%,%1%,%1%)')
def ellint_rf_2(x, y, z):
    return ellint_rf(x, y, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.ellint_rc import ellint_rc_imp
