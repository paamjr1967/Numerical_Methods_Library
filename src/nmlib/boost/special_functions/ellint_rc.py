"""ellint_rc

Copyright (c) 2006 Xiaogang Zhang, 2015 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_rc.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_rc_imp(x, y):
    function = 'boost::math::ellint_rc<%1%>(%1%,%1%)'
    if x < 0.0:
        return _raise_domain_error(function, 'Argument x must be non-negative but got %1%', x)
    if y == 0.0:
        return _raise_domain_error(function, 'Argument y must not be zero but got %1%', y)
    prefix = 0.0
    result = 0.0
    if y < 0.0:
        prefix = _sqrt(_div(x, x - y))
        x = x - y
        y = -y
    else:
        prefix = 1.0
    if x == 0.0:
        result = _div(1.5707963267948966, _sqrt(y))
    elif x == y:
        result = _div(1.0, _sqrt(x))
    elif y > x:
        result = _div(_atan(_sqrt(_div(y - x, x))), _sqrt(y - x))
    else:
        if _div(y, x) > 0.5:
            arg = _sqrt(_div(x - y, x))
            result = _div(log1p(arg) - log1p(-arg), 2.0 * _sqrt(x - y))
        else:
            result = _div(_log(_div(_sqrt(x) + _sqrt(x - y), _sqrt(y))), _sqrt(x - y))
    return prefix * result
def ellint_rc(x, y):
    return checked_narrowing_cast(ellint_rc_imp(x, y), 'boost::math::ellint_rc<%1%>(%1%,%1%)')
def ellint_rc_2(x, y):
    return ellint_rc(x, y)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.log1p import log1p
