"""asinh

(C) Copyright Eric Ford & Hubert Holin 2001.
(C) Copyright John Maddock 2008.

Translated from boost/math/special_functions/asinh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

def asinh_imp(x):
    if _isnan(x):
        return _raise_domain_error('boost::math::asinh<%1%>(%1%)', 'asinh requires a finite argument, but got x = %1%.', x)
    if x >= 0.0001220703125:
        if x > 67108864.0:
            return 0.6931471805599453 + _log(x) + _div(1.0, 4.0 * x * x)
        if x < 0.5:
            return log1p(x + sqrt1pm1(x * x))
        return _log(x + _sqrt(x * x + 1.0))
    if x <= -0.0001220703125:
        return -asinh_3(-x)
    result = x
    if abs(x) >= 1.4901161193847656e-08:
        x3 = x * x * x
        result -= x3/6.0
    return result
def asinh_2(x):
    return asinh_3(x)
def asinh_3(x):
    return checked_narrowing_cast(asinh_imp(x), 'boost::math::asinh<%1%>(%1%)')

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.log1p import log1p
from ..special_functions.sqrt1pm1 import sqrt1pm1
