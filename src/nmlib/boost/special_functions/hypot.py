"""hypot

(C) Copyright John Maddock 2005-2006.

Translated from boost/math/special_functions/hypot.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def hypot_imp(x, y):
    x = abs(x)
    y = abs(y)
    if True and (x == _inf or y == _inf):
        return _raise_overflow_error('boost::math::hypot<%1%>(%1%,%1%)', None)
    if y > x:
        x, y = y, x
    if x * 2.220446049250313e-16 >= y:
        return x
    rat = _div(y, x)
    return x * _sqrt(1.0 + rat * rat)
def hypot(x, y):
    return hypot_imp(x, y)
