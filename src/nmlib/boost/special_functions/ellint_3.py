"""ellint_3

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2006 John Maddock

Translated from boost/math/special_functions/ellint_3.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_pi_imp(v, phi, k, vc):
    function = 'boost::math::ellint_3<%1%>(%1%,%1%,%1%)'
    sphi = _sin(abs(phi))
    result = 0.0
    if k * k * sphi * sphi > 1.0:
        return _raise_domain_error(function, 'Got k = %1%, function requires |k| <= 1', k)
    if v == 0.0:
        return phi if k == 0.0 else ellint_f_imp_2(phi, k)
    if v > 0.0 and _div(1.0, v) < sphi * sphi:
        return _raise_domain_error(function, 'Got v = %1%, but result is complex for v > 1 / sin^2(phi)', v)
    if v == 1.0:
        if k == 0.0:
            return _tan(phi)
        m = k * k
        result = _sqrt(1.0 - m * sphi * sphi) * _tan(phi) - ellint_e_imp(phi, k)
        result = _div(result, 1.0 - m)
        result += ellint_f_imp_2(phi, k)
        return result
    if phi == 1.5707963267948966:
        return ellint_pi_imp_2(v, k, vc)
    if phi > 1.5707963267948966 or phi < 0.0:
        if abs(phi) > 4503599627370496.0:
            result = (2.0 * abs(phi) * ellint_pi_imp_2(v, k, vc))/3.141592653589793
        else:
            rphi = fmod_workaround(abs(phi), 1.5707963267948966)
            m2 = round__3((abs(phi) - rphi)/1.5707963267948966)
            sign = 1
            if m2 != 0.0 and k >= 1.0:
                return _raise_domain_error(function, 'Got k=1 and phi=%1% but the result is complex in that domain', phi)
            if fmod_workaround(m2, 2.0) > 0.5:
                m2 += 1.0
                sign = -1
                rphi = 1.5707963267948966 - rphi
            result = float(sign) * ellint_pi_imp(v, rphi, k, vc)
            if m2 > 0.0 and vc > 0.0:
                result += m2 * ellint_pi_imp_2(v, k, vc)
        return -result if phi < 0.0 else result
    if k == 0.0:
        if v < 1.0:
            vcr = _sqrt(vc)
            return _div(_atan(vcr * _tan(phi)), vcr)
        vcr2 = _sqrt(-vc)
        arg = vcr2 * _tan(phi)
        return _div(log1p(arg) - log1p(-arg), 2.0 * vcr2)
    if v < 0.0 and abs(k) <= 1.0:
        k2 = k * k
        N = _div(k2 - v, 1.0 - v)
        Nm1 = _div(1.0 - k2, 1.0 - v)
        p2 = -v * N
        t = 0.0
        if p2 <= 2.2250738585072014e-308:
            p2 = _sqrt(-v) * _sqrt(N)
        else:
            p2 = _sqrt(p2)
        delta = _sqrt(1.0 - k2 * sphi * sphi)
        if N > k2:
            result = ellint_pi_imp(N, phi, k, Nm1)
            result *= _div(v, v - 1.0)
            result *= _div(k2 - 1.0, v - k2)
        if k != 0.0:
            t = ellint_f_imp_2(phi, k)
            t *= _div(k2, k2 - v)
            result += t
        t = _div(v, (k2 - v) * (v - 1.0))
        if t > 2.2250738585072014e-308:
            result += _atan(_div(p2/2.0 * _sin(2.0 * phi), delta)) * _sqrt(t)
        else:
            result += _atan(_div(p2/2.0 * _sin(2.0 * phi), delta)) * _sqrt(abs(_div(1.0, k2 - v))) * _sqrt(abs(_div(v, v - 1.0)))
        return result
    if k == 1.0:
        result = _sqrt(v) * atanh_2(_sqrt(v) * _sin(phi)) - _log(_div(1.0, _cos(phi)) + _tan(phi))
        result = _div(result, v - 1.0)
        return result
    x = 0.0
    y = 0.0
    z = 0.0
    p = 0.0
    t2 = 0.0
    cosp = _cos(phi)
    x = cosp * cosp
    t2 = sphi * sphi
    y = 1.0 - k * k * t2
    z = 1.0
    if v * t2 < 0.5:
        p = 1.0 - v * t2
    else:
        p = x + vc * t2
    result = sphi * (ellint_rf_imp(x, y, z) + (v * t2 * ellint_rj_imp(x, y, z, p))/3.0)
    return result
def ellint_pi_imp_2(v, k, vc):
    function = 'boost::math::ellint_pi<%1%>(%1%,%1%)'
    if abs(k) >= 1.0:
        return _raise_domain_error(function, 'Got k = %1%, function requires |k| <= 1', k)
    if vc <= 0.0:
        return _raise_domain_error(function, 'Got v = %1%, function requires v < 1', v)
    if v == 0.0:
        return 1.5707963267948966 if k == 0.0 else ellint_1_5(k)
    if v < 0.0:
        k2 = k * k
        N = _div(k2 - v, 1.0 - v)
        Nm1 = _div(1.0 - k2, 1.0 - v)
        result = 0.0
        result = ellint_pi_imp_2(N, k, Nm1)
        result *= _div(-v, 1.0 - v)
        result *= _div(1.0 - k2, k2 - v)
        result += _div(ellint_1_5(k) * k2, k2 - v)
        return result
    x = 0.0
    y = 1.0 - k * k
    z = 1.0
    p = vc
    value = ellint_rf_imp(x, y, z) + (v * ellint_rj_imp(x, y, z, p))/3.0
    return value
def ellint_3(k, v, phi):
    return ellint_3_3(k, v, phi)
def ellint_3_2(k, v):
    return checked_narrowing_cast(ellint_pi_imp_2(v, k, 1.0 - v), 'boost::math::ellint_3<%1%>(%1%,%1%)')
def ellint_3_3(k, v, phi):
    return checked_narrowing_cast(ellint_pi_imp(v, phi, k, 1.0 - v), 'boost::math::ellint_3<%1%>(%1%,%1%,%1%)')
def ellint_3_4(k, v, phi):
    return ellint_3(k, v, phi)
def ellint_3_5(k, v):
    return ellint_3_2(k, v)
def ellint_3_6(k, v):
    return ellint_3_5(k, v)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.atanh import atanh_2
from ..special_functions.ellint_1 import ellint_1_5, ellint_f_imp_2
from ..special_functions.ellint_2 import ellint_e_imp
from ..special_functions.ellint_rf import ellint_rf_imp
from ..special_functions.ellint_rj import ellint_rj_imp
from ..special_functions.log1p import log1p
from ..special_functions.round import round__3
from ..tools.workaround import fmod_workaround
