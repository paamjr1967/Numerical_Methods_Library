"""atanh

(C) Copyright John Maddock 2005.

Translated from boost/math/complex/atanh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _changesign, _isinf, _isnan, _signbit

def atanh(z):
    x = abs(z.real)
    y = abs(z.imag)
    real = 0.0
    imag = 0.0
    safe_upper = safe_max(2.0)
    safe_lower = safe_min(2.0)
    if _isnan(x):
        if _isnan(y):
            return complex(x, x)
        if _isinf(y):
            return complex(0.0, -1.5707963267948966 if _signbit(z.imag) != 0 else 1.5707963267948966)
        return complex(x, x)
    elif _isnan(y):
        if x == 0.0:
            return complex(x, y)
        if _isinf(x):
            return complex(0.0, y)
        return complex(y, y)
    elif ((x > safe_lower and x < safe_upper) and y > safe_lower) and y < safe_upper:
        yy = y * y
        mxm1 = 1.0 - x
        real = log1p_2(_div(4.0 * x, mxm1 * mxm1 + yy))
        real = real/4.0
        if _signbit(z.real) != 0:
            real = _changesign(real)
        imag = _atan2(y * 2.0, mxm1 * (1.0 + x) - yy)
        imag = imag/2.0
        if z.imag < 0.0:
            imag = _changesign(imag)
    else:
        mxm1_2 = 1.0 - x
        if x >= safe_upper:
            if _isinf(x) or _isinf(y):
                real = 0.0
            elif y >= safe_upper:
                real = log1p_2(_div(_div(4.0, y), _div(x, y) + _div(y, x)))
            elif y > 1.0:
                real = log1p_2(_div(4.0, x + _div(y * y, x)))
            else:
                real = log1p_2(_div(4.0, x))
        elif y >= safe_upper:
            if x > 1.0:
                real = log1p_2(_div(_div(4.0 * x, y), y + _div(mxm1_2 * mxm1_2, y)))
            else:
                real = _div(_div(4.0 * x, y), y)
        elif x != 1.0:
            div = mxm1_2 * mxm1_2
            if y > safe_lower:
                div += y * y
            real = log1p_2(_div(4.0 * x, div))
        else:
            real = _changesign(2.0 * (_log(y) - 0.6931471805599453))
        real = real/4.0
        if _signbit(z.real) != 0:
            real = _changesign(real)
        if x >= safe_upper or y >= safe_upper:
            imag = 3.141592653589793
        elif x <= safe_lower:
            if y <= safe_lower:
                imag = _atan2(2.0 * y, 1.0)
            else:
                if y == 0.0 and x == 0.0:
                    imag = 0.0
                else:
                    imag = _atan2(2.0 * y, 1.0 - y * y)
        else:
            if y == 0.0 and x == 1.0:
                imag = 0.0
            else:
                imag = _atan2(2.0 * y, mxm1_2 * (1.0 + x))
        imag = imag/2.0
        if _signbit(z.imag) != 0:
            imag = _changesign(imag)
    return complex(real, imag)

# names of other modules; imported last because the modules refer to each other
from ..complex.details import safe_max, safe_min
from ..special_functions.log1p import log1p_2
