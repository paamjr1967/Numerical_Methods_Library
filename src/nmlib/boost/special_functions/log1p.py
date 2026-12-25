"""log1p

(C) Copyright John Maddock 2005-2006.

Translated from boost/math/special_functions/log1p.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class log1p_series():
    def __init__(self, x):
        self.k = 0
        self.m_mult = -x
        self.m_prod = -1.0
    def __call__(self):
        self.m_prod *= self.m_mult
        return _div(self.m_prod, float(_preinc((self.__dict__, 'k'), 1)))
def log1p(x):
    if x < -1.0:
        return _raise_domain_error('log1p<%1%>(%1%)', 'log1p(x) requires x > -1, but got x = %1%.', x)
    if x == -1.0:
        return -_raise_overflow_error('log1p<%1%>(%1%)', None)
    return _log1p(x)
def log1p_2(x):
    return log1p(x)
def log1pmx(x):
    function = 'boost::math::log1pmx<%1%>(%1%)'
    if x < -1.0:
        return _raise_domain_error(function, 'log1pmx(x) requires x > -1, but got x = %1%.', x)
    if x == -1.0:
        return -_raise_overflow_error(function, None)
    a = abs(x)
    if a > 0.949999988079071:
        return _log(1.0 + x) - x
    if a < 2.220446049250313e-16:
        return (-x * x)/2.0
    s = log1p_series(x)
    s()
    max_iter = [1000000]
    result = sum_series_24(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations(function, max_iter[0])
    return result
def log1pmx_2(x):
    return log1pmx(x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations
from ..tools.series import sum_series_24
