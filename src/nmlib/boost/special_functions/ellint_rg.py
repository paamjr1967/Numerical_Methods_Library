"""ellint_rg

Copyright (c) 2015 John Maddock

Translated from boost/math/special_functions/ellint_rg.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_rg_imp(x, y, z):
    function = 'boost::math::ellint_rf<%1%>(%1%,%1%,%1%)'
    if (x < 0.0 or y < 0.0) or z < 0.0:
        return _raise_domain_error(function, 'domain error, all arguments must be non-negative, only sensible result is %1%.', _nan)
    if x < y:
        x, y = y, x
    if x < z:
        x, z = z, x
    if y > z:
        y, z = z, y
    if x == z:
        if y == z:
            return _sqrt(x)
        if y == 0.0:
            return (3.141592653589793 * _sqrt(x))/4.0
        x, y = y, x
        return _sqrt(z)/2.0 if x == 0.0 else (z * ellint_rc_imp(x, z) + _sqrt(x))/2.0
    elif y == z:
        return _sqrt(x)/2.0 if y == 0.0 else (y * ellint_rc_imp(x, y) + _sqrt(x))/2.0
    elif y == 0.0:
        y, z = z, y
        xn = _sqrt(x)
        yn = _sqrt(y)
        x0 = xn
        y0 = yn
        sum_ = 0.0
        sum_pow = 0.25
        while abs(xn - yn) >= 4.0233135223388675e-08 * abs(xn):
            t = _sqrt(xn * yn)
            xn = (xn + yn)/2.0
            yn = t
            sum_pow *= 2.0
            sum_ += sum_pow * pow__23(xn - yn)
        RF = _div(3.141592653589793, xn + yn)
        return ((pow__23((x0 + y0)/2.0) - sum_) * RF)/2.0
    return (z * ellint_rf_imp(x, y, z) - ((x - z) * (y - z) * ellint_rd_imp(x, y, z))/3.0 + _sqrt(_div(x * y, z)))/2.0
def ellint_rg(x, y, z):
    return checked_narrowing_cast(ellint_rg_imp(x, y, z), 'boost::math::ellint_rf<%1%>(%1%,%1%,%1%)')
def ellint_rg_2(x, y, z):
    return ellint_rg(x, y, z)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_rc import ellint_rc_imp
from ..special_functions.ellint_rd import ellint_rd_imp
from ..special_functions.ellint_rf import ellint_rf_imp
from ..special_functions.pow import pow__23
