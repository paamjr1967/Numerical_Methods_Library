"""hankel

Copyright John Maddock 2012.
Copyright Matt Borland 2024.

Translated from boost/math/special_functions/hankel.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def hankel_imp(v, x, sign):
    function = 'boost::math::cyl_hankel_1<%1%>(%1%,%1%)'
    if x < 0.0:
        isint_v = _floor(v) == v
        j = [0.0]
        y = [0.0]
        bessel_jy(v, -x, (j, 0), (y, 0), 3)
        cx = complex(x)
        cv = complex(v)
        j_result = complex(0.0)
        y_result = complex(0.0)
        if isint_v:
            s = -1 if (iround_2(v) & 1) != 0 else 1
            j_result = j[0] * float(s)
            y_result = float(s) * (y[0] - 0.6366197723675814 * (_log(-x) - _clog(cx)) * j[0])
        else:
            j_result = _cpow(cx, v) * _cpow(-cx, -v) * j[0]
            p1 = _pow(-x, v)
            p2 = _cpow(cx, v)
            y_result = _cdiv(p1 * y[0], p2) + _cdiv((_cdiv(p2, p1) - _cdiv(p1, p2)) * j[0], _tan(3.141592653589793 * v))
        y_result = complex(float(-sign) * y_result.imag, float(sign) * y_result.real)
        return j_result + y_result
    if x == 0.0:
        if v == 0.0:
            return complex(1.0, float(sign) * -_raise_overflow_error(function, None))
        return complex(_raise_overflow_error(function, None), float(sign) * _raise_overflow_error(function, None))
    j2 = [0.0]
    y2 = [0.0]
    bessel_jy(v, x, (j2, 0), (y2, 0), 3)
    return complex(j2[0], float(sign) * y2[0])
def hankel_imp_2(v, x, sign):
    ival = iconv(v)
    if 0.0 == v - float(ival):
        return hankel_imp_3(ival, x, sign)
    return hankel_imp(v, x, sign)
def hankel_imp_3(v, x, sign):
    if abs(v) < 200 and x > 0.0:
        return complex(bessel_jn(v, x), float(sign) * bessel_yn(v, x))
    return hankel_imp(float(v), x, sign)
def sph_hankel_imp(v, x, sign):
    return _cdiv(1.2533141373155003 * hankel_imp(v + 0.5, x, sign), _csqrt(complex(x)))
def cyl_hankel_1(v, x):
    return checked_narrowing_cast_2(hankel_imp_2(v, x, 1), 'boost::math::cyl_hankel_1<%1%>(%1%,%1%)')
def cyl_hankel_1_2(v, x):
    return cyl_hankel_1(v, x)
def cyl_hankel_2(v, x):
    return checked_narrowing_cast_2(hankel_imp_2(v, x, -1), 'boost::math::cyl_hankel_1<%1%>(%1%,%1%)')
def cyl_hankel_2_2(v, x):
    return cyl_hankel_2(v, x)
def sph_hankel_1(v, x):
    return checked_narrowing_cast_2(sph_hankel_imp(v, x, 1), 'boost::math::sph_hankel_1<%1%>(%1%,%1%)')
def sph_hankel_1_2(v, x):
    return sph_hankel_1(v, x)
def sph_hankel_2(v, x):
    return checked_narrowing_cast_2(sph_hankel_imp(v, x, -1), 'boost::math::sph_hankel_1<%1%>(%1%,%1%)')
def sph_hankel_2_2(v, x):
    return sph_hankel_2(v, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast_2
from ..special_functions.detail.bessel_jn import bessel_jn
from ..special_functions.detail.bessel_jy import bessel_jy
from ..special_functions.detail.bessel_yn import bessel_yn
from ..special_functions.detail.iconv import iconv
from ..special_functions.round import iround_2
