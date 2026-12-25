"""binomial

Copyright John Maddock 2006.

Translated from boost/math/special_functions/binomial.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def binomial_coefficient(n, k):
    function = 'boost::math::binomial_coefficient<%1%>(unsigned, unsigned)'
    if k > n:
        return _raise_domain_error(function, 'The binomial coefficient is undefined for k > n, but got k = %1%.', float(k))
    result = 0.0
    if k == 0 or k == n:
        return 1.0
    if k == 1 or k == (n - 1) & 0xffffffff:
        return float(n)
    if n <= 170:
        result = unchecked_factorial(n)
        result = _div(result, unchecked_factorial((n - k) & 0xffffffff))
        result = _div(result, unchecked_factorial(k))
    else:
        if k < (n - k) & 0xffffffff:
            result = float(k) * beta_4(float(k), float((((n - k) & 0xffffffff) + 1) & 0xffffffff))
        else:
            result = float((n - k) & 0xffffffff) * beta_4(float(k + 1), float((n - k) & 0xffffffff))
        if result == 0.0:
            return _raise_overflow_error(function, None)
        result = _div(1.0, result)
    return _ceil(result - 0.5)
def binomial_coefficient_2(n, k):
    return binomial_coefficient(n, k)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.beta import beta_4
from ..special_functions.detail.unchecked_factorial import unchecked_factorial
