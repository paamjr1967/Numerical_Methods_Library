"""hypergeometric_cdf

Copyright 2008 John Maddock

Translated from boost/math/distributions/detail/hypergeometric_cdf.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def hypergeometric_cdf_imp(x, r, n, N, invert):
    result = 0.0
    mode = _floor(_div(float(r + 1) * float(n + 1), float(N + 2)))
    if float(x) < mode:
        result = hypergeometric_pdf(x, r, n, N)
        diff = result
        lower_limit = max(0, _s64(n + r) - _s64(N)) & 0xffffffffffffffff
        while diff > (1.0 if invert else result) * 2.220446049250313e-16:
            diff = _div(float(x) * float((((N + x - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) * diff, float((1 + n - x) & 0xffffffffffffffff) * float((1 + r - x) & 0xffffffffffffffff))
            result += diff
            if x == lower_limit:
                break
            x = (x - 1) & 0xffffffffffffffff
    else:
        invert = not invert
        upper_limit = min(r, n)
        if x != upper_limit:
            x += 1
            result = hypergeometric_pdf(x, r, n, N)
            diff2 = result
            while x <= upper_limit and diff2 > (1.0 if invert else result) * 2.220446049250313e-16:
                diff2 = _div(float((n - x) & 0xffffffffffffffff) * float((r - x) & 0xffffffffffffffff) * diff2, float(x + 1) * float((((N + x + 1 - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff))
                result += diff2
                x += 1
    if invert:
        result = 1.0 - result
    return result
def hypergeometric_cdf(x, r, n, N, invert):
    result = 0.0
    result = hypergeometric_cdf_imp(x, r, n, N, invert)
    if result > 1.0:
        result = 1.0
    if result < 0.0:
        result = 0.0
    return checked_narrowing_cast(result, 'boost::math::hypergeometric_cdf<%1%>(%1%,%1%,%1%,%1%)')

# names of other modules; imported last because the modules refer to each other
from ...distributions.detail.hypergeometric_pdf import hypergeometric_pdf
from ...policies.error_handling import checked_narrowing_cast
