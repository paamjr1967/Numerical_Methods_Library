"""acos

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/acos.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _changesign, _isinf, _isnan, _signbit

half_pi = 1.5707963267948966
def acos(z):
    x = abs(z.real)
    y = abs(z.imag)
    real = 0.0
    imag = 0.0
    if _isinf(x):
        if _isinf(y):
            real = 0.7853981633974483
            imag = _inf
        else:
            if _isnan(y):
                return complex(y, -_inf)
            real = 0.0
            imag = _inf
    elif _isnan(x):
        if _isinf(y):
            return complex(x, _inf if _signbit(z.imag) != 0 else -_inf)
        return complex(x, x)
    elif _isinf(y):
        real = 1.5707963267948966
        imag = _inf
    else:
        if _isnan(y):
            return complex(half_pi if x == 0.0 else y, y)
        if y == 0.0 and x <= 1.0:
            return complex(1.5707963267948966 if x == 0.0 else _acos(z.real), _changesign(z.imag))
        safe_max_v = safe_max(8.0)
        safe_min_v = safe_min(4.0)
        xp1 = 1.0 + x
        xm1 = x - 1.0
        if ((x < safe_max_v and x > safe_min_v) and y < safe_max_v) and y > safe_min_v:
            yy = y * y
            r = _sqrt(xp1 * xp1 + yy)
            s = _sqrt(xm1 * xm1 + yy)
            a = 0.5 * (r + s)
            b = _div(x, a)
            if b <= 0.6417:
                real = _acos(b)
            else:
                apx = a + x
                if x <= 1.0:
                    real = _atan(_div(_sqrt(0.5 * apx * (_div(yy, r + xp1) + (s - xm1))), x))
                else:
                    real = _atan(_div(y * _sqrt(0.5 * (_div(apx, r + xp1) + _div(apx, s + xm1))), x))
            if a <= 10.0:
                am1 = 0.0
                if x < 1.0:
                    am1 = 0.5 * (_div(yy, r + xp1) + _div(yy, s - xm1))
                else:
                    am1 = 0.5 * (_div(yy, r + xp1) + (s + xm1))
                imag = log1p_2(am1 + _sqrt(am1 * (a + 1.0)))
            else:
                imag = _log(a + _sqrt(a * a - 1.0))
        else:
            if y <= 2.220446049250313e-16 * abs(xm1):
                if x < 1.0:
                    real = _acos(x)
                    imag = _div(y, _sqrt(xp1 * (1.0 - x)))
                else:
                    if _div(1.7976931348623157e+308, xp1) > xm1:
                        real = _div(y, _sqrt(xm1 * xp1))
                        imag = log1p_2(xm1 + _sqrt(xp1 * xm1))
                    else:
                        real = _div(y, x)
                        imag = 0.6931471805599453 + _log(x)
            elif y <= safe_min_v:
                real = _sqrt(y)
                imag = _sqrt(y)
            elif 2.220446049250313e-16 * y - 1.0 >= x:
                real = 1.5707963267948966
                imag = 0.6931471805599453 + _log(y)
            elif x > 1.0:
                real = _atan(_div(y, x))
                xoy = _div(x, y)
                imag = 0.6931471805599453 + _log(y) + 0.5 * log1p_2(xoy * xoy)
            else:
                real = 1.5707963267948966
                a2 = _sqrt(1.0 + y * y)
                imag = 0.5 * log1p_2(2.0 * y * (y + a2))
    if _signbit(z.real) != 0:
        real = 3.141592653589793 - real
    if not (_signbit(z.imag) != 0):
        imag = _changesign(imag)
    return complex(real, imag)

# names of other modules; imported last because the modules refer to each other
from ..complex.details import safe_max, safe_min
from ..special_functions.log1p import log1p_2
