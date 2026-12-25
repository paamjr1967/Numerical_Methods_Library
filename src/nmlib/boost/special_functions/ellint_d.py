"""ellint_d

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2006 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_d.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_d_imp(phi, k):
    invert = False
    if phi < 0.0:
        phi = abs(phi)
        invert = True
    result = 0.0
    if phi >= 1.7976931348623157e+308:
        result = _raise_overflow_error('boost::math::ellint_d<%1%>(%1%,%1%)', None)
    elif phi > 4503599627370496.0:
        result = (2.0 * phi * ellint_d_imp_2(k))/3.141592653589793
    else:
        rphi = fmod_workaround(phi, 1.5707963267948966)
        m = round__3((phi - rphi)/1.5707963267948966)
        s = 1
        if fmod_workaround(m, 2.0) > 0.5:
            m += 1.0
            s = -1
            rphi = 1.5707963267948966 - rphi
        sinp = _sin(rphi)
        cosp = _cos(rphi)
        c = _div(1.0, sinp * sinp)
        cm1 = _div(cosp * cosp, sinp * sinp)
        k2 = k * k
        if k2 * sinp * sinp > 1.0:
            return _raise_domain_error('boost::math::ellint_d<%1%>(%1%, %1%)', 'The parameter k is out of range, got k = %1%', k)
        elif rphi == 0.0:
            result = 0.0
        else:
            result = (float(s) * ellint_rd_imp(cm1, c - k2, c))/3.0
        if m != 0.0:
            result += m * ellint_d_imp_2(k)
    return -result if invert else result
def ellint_d_imp_2(k):
    if abs(k) >= 1.0:
        return _raise_domain_error('boost::math::ellint_d<%1%>(%1%)', 'Got k = %1%, function requires |k| <= 1', k)
    if abs(k) <= 1.4901161193847656e-08:
        return 0.7853981633974483
    x = 0.0
    t = k * k
    y = 1.0 - t
    z = 1.0
    value = ellint_rd_imp(x, y, z)/3.0
    return value
def ellint_d(k):
    return checked_narrowing_cast(ellint_d_imp_2(k), 'boost::math::ellint_d<%1%>(%1%)')
def ellint_d_2(k, phi):
    return ellint_d_6(k, phi)
def ellint_d_3(k):
    return ellint_d_5(k)
def ellint_d_4(k, phi):
    return ellint_d_2(k, phi)
def ellint_d_5(k):
    return ellint_d(k)
def ellint_d_6(k, phi):
    return checked_narrowing_cast(ellint_d_imp(phi, k), 'boost::math::ellint_2<%1%>(%1%,%1%)')

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_rd import ellint_rd_imp
from ..special_functions.round import round__3
from ..tools.workaround import fmod_workaround
