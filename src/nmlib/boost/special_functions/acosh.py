"""acosh

(C) Copyright Eric Ford 2001 & Hubert Holin.
(C) Copyright John Maddock 2008.

Translated from boost/math/special_functions/acosh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

def acosh_imp(x):
    if x < 1.0 or _isnan(x):
        return _raise_domain_error('boost::math::acosh<%1%>(%1%)', 'acosh requires x >= 1, but got x = %1%.', x)
    if x - 1.0 >= 1.4901161193847656e-08:
        if x > 67108864.0:
            return _log(x) + 0.6931471805599453
        if x < 1.5:
            y = x - 1.0
            return log1p(y + _sqrt(y * y + 2.0 * y))
        return _log(x + _sqrt(x * x - 1.0))
    y2 = x - 1.0
    result = _sqrt(2.0 * y2) * (1.0 - y2/12.0 + (3.0 * y2 * y2)/160.0)
    return result
def acosh_2(x):
    return checked_narrowing_cast(acosh_imp(x), 'boost::math::acosh<%1%>(%1%)')
def acosh_3(x):
    return acosh_2(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.log1p import log1p
