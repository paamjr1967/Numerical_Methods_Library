"""ellint_rj

Copyright (c) 2006 Xiaogang Zhang, 2015 John Maddock
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/ellint_rj.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ellint_rc1p_imp(y):
    result = 0.0
    if y < -1.0:
        result = _sqrt(_div(1.0, -y)) * ellint_rc_imp(-y, -1.0 - y)
    elif y == 0.0:
        result = 1.0
    elif y > 0.0:
        result = _div(_atan(_sqrt(y)), _sqrt(y))
    else:
        if y > -0.5:
            arg = _sqrt(-y)
            result = _div(log1p(arg) - log1p(-arg), 2.0 * _sqrt(-y))
        else:
            result = _div(_log(_div(1.0 + _sqrt(-y), _sqrt(1.0 + y))), _sqrt(-y))
    return result
def ellint_rc1p_series(e):
    sum_ = 1.0
    term = 1.0
    for k in range(1, 10000):
        term *= -e
        t = _div(term, float(2 * k + 1))
        sum_ += t
        if abs(t) < 2.220446049250313e-16:
            break
    return sum_
def ellint_rj_imp_final(x, y, z, p):
    if x == y:
        if x == z:
            if x == p:
                return _div(1.0, x * _sqrt(x))
            return _div(3.0 * (ellint_rc_imp(x, p) - _div(1.0, _sqrt(x))), x - p)
        x, z = z, x
        if y == p:
            return ellint_rd_imp(x, y, y)
        elif _div(max(y, p), min(y, p)) > 1.2:
            return _div(3.0 * (ellint_rc_imp(x, y) - ellint_rc_imp(x, p)), p - y)
    if y == z:
        if y == p:
            return ellint_rd_imp(x, y, y)
        elif _div(max(y, p), min(y, p)) > 1.2:
            return _div(3.0 * (ellint_rc_imp(x, y) - ellint_rc_imp(x, p)), p - y)
    if z == p:
        return ellint_rd_imp(x, y, z)
    xn = x
    yn = y
    zn = z
    pn = p
    An = (x + y + z + 2.0 * p)/5.0
    A0 = An
    delta = (p - x) * (p - y) * (p - z)
    high_precision = False
    order = 7
    rc_series_limit = 0.0
    Q = (_pow(4.4408920985006264e-17, -0.125) if False else _sqrt(_sqrt(_sqrt(2.251799813685248e+16)))) * max(max(abs(An - x), abs(An - y)), max(abs(An - z), abs(An - p)))
    n = 0
    lambda_ = 0.0
    Dn = 0.0
    En = 0.0
    rx = 0.0
    ry = 0.0
    rz = 0.0
    rp = 0.0
    fmn = 1.0
    RC_sum = 0.0
    series_limit = _sqrt(6.0554544523933395e-06)
    n = 0
    while n < 1000000:
        rx = _sqrt(xn)
        ry = _sqrt(yn)
        rz = _sqrt(zn)
        rp = _sqrt(pn)
        Dn = (rp + rx) * (rp + ry) * (rp + rz)
        En = _div(delta, Dn)
        En = _div(En, Dn)
        if abs(En) < series_limit:
            RC_sum += _div(fmn, Dn) * (1.0 + En * (-0.3333333333333333 + En * (0.2 + En * (-0.14285714285714285 + En * (0.1111111111111111 + En * -0.09090909090909091)))))
        elif abs(En) <= 0.0:
            RC_sum += _div(fmn, Dn) * ellint_rc1p_series(En)
        elif En < -0.5 and En > -1.5:
            b = _div(2.0 * rp * (pn + rx * (ry + rz) + ry * rz), Dn)
            RC_sum += _div(fmn, Dn) * ellint_rc_imp(1.0, b)
        else:
            RC_sum += _div(fmn, Dn) * ellint_rc1p_imp(En)
        lambda_ = rx * ry + rx * rz + ry * rz
        An = (An + lambda_)/4.0
        fmn = fmn/4.0
        if fmn * Q < An:
            break
        xn = (xn + lambda_)/4.0
        yn = (yn + lambda_)/4.0
        zn = (zn + lambda_)/4.0
        pn = (pn + lambda_)/4.0
        delta = delta/64.0
        n += 1
    X = _div(fmn * (A0 - x), An)
    Y = _div(fmn * (A0 - y), An)
    Z = _div(fmn * (A0 - z), An)
    P = (-X - Y - Z)/2.0
    E2 = X * Y + X * Z + Y * Z - 3.0 * P * P
    E3 = X * Y * Z + 2.0 * E2 * P + 4.0 * P * P * P
    E4 = (2.0 * X * Y * Z + E2 * P + 3.0 * P * P * P) * P
    E5 = X * Y * Z * P * P
    result = _div(fmn, An * _sqrt(An)) * (1.0 - (3.0 * E2)/14.0 + E3/6.0 + (9.0 * E2 * E2)/88.0 - (3.0 * E4)/22.0 - (9.0 * E2 * E3)/52.0 + (3.0 * E5)/26.0 - (E2 * E2 * E2)/16.0 + (3.0 * E3 * E3)/40.0 + (3.0 * E2 * E4)/20.0 + (45.0 * E2 * E2 * E3)/272.0 - (9.0 * (E3 * E4 + E2 * E5))/68.0)
    result += 6.0 * RC_sum
    return result
def ellint_rj_imp(x, y, z, p):
    function = 'boost::math::ellint_rj<%1%>(%1%,%1%,%1%)'
    if x < 0.0:
        return _raise_domain_error(function, 'Argument x must be non-negative, but got x = %1%', x)
    if y < 0.0:
        return _raise_domain_error(function, 'Argument y must be non-negative, but got y = %1%', y)
    if z < 0.0:
        return _raise_domain_error(function, 'Argument z must be non-negative, but got z = %1%', z)
    if p == 0.0:
        return _raise_domain_error(function, 'Argument p must not be zero, but got p = %1%', p)
    if (x + y == 0.0 or y + z == 0.0) or z + x == 0.0:
        return _raise_domain_error(function, 'At most one argument can be zero, only possible result is %1%.', _nan)
    if p < 0.0:
        if x > y:
            x, y = y, x
        if y > z:
            y, z = z, y
        if x > y:
            x, y = y, x
        q = -p
        p = _div(z * (x + y + q) - x * y, z + q)
        value = (p - z) * ellint_rj_imp_final(x, y, z, p)
        value -= 3.0 * ellint_rf_imp(x, y, z)
        value += 3.0 * _sqrt(_div(x * y * z, x * y + p * q)) * ellint_rc_imp(x * y + p * q, p * q)
        value = _div(value, z + q)
        return value
    return ellint_rj_imp_final(x, y, z, p)
def ellint_rj(x, y, z, p):
    return checked_narrowing_cast(ellint_rj_imp(x, y, z, p), 'boost::math::ellint_rj<%1%>(%1%,%1%,%1%,%1%)')
def ellint_rj_2(x, y, z, p):
    return ellint_rj(x, y, z, p)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.ellint_rc import ellint_rc_imp
from ..special_functions.ellint_rd import ellint_rd_imp
from ..special_functions.ellint_rf import ellint_rf_imp
from ..special_functions.log1p import log1p
