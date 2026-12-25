"""hypergeometric_quantile

Copyright 2008 John Maddock

Translated from boost/math/distributions/detail/hypergeometric_quantile.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class hypergeometric_quantile_result():
    def __init__(self):
        self.up = 0
        self.nearest = 0
        self.ambiguous = False
def hypergeometric_quantile_imp(p, q, c, caller_epsilon, r, n, N):
    eps = max(2.220446049250313e-16, caller_epsilon)
    fudge = eps * float(100 if N <= 104723 else 4 * N)
    converted = 4.0 * eps
    base = max(0, _s32(n + r) - _s32(N)) & 0xffffffffffffffff
    lim = min(r, n)
    res = hypergeometric_quantile_result()
    if p <= 0.5:
        x = base
        diff = hypergeometric_pdf(x, r, n, N)
        if diff == 0.0:
            x += 1
            log_pdf = lgamma_4(float(n + 1)) + lgamma_4(float(r + 1)) + lgamma_4(float((((N - n) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) + lgamma_4(float((((N - r) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - lgamma_4(float(N + 1)) - lgamma_4(float(x + 1)) - lgamma_4(float((((n - x) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - lgamma_4(float((((r - x) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - lgamma_4(float((((((((N - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) + x) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff))
            while log_pdf < log_min_value():
                log_pdf += -_log(float(x + 1)) + _log(float((n - x) & 0xffffffffffffffff)) + _log(float((r - x) & 0xffffffffffffffff)) - _log(float((((((((N - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) + x) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff))
                x += 1
            diff = hypergeometric_pdf(x, r, n, N)
        cum = diff
        prev = 0.0
        while cum < p and x < lim:
            diff = _div(float((n - x) & 0xffffffffffffffff) * float((r - x) & 0xffffffffffffffff) * diff, float(x + 1) * float((((N + x + 1 - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff)) if diff > 1.7800590868057611e-307 else hypergeometric_pdf(x + 1, r, n, N)
            x += 1
            prev = cum
            cum += diff
        res.up = x
        res.nearest = (x - 1) & 0xffffffffffffffff if x != base and p < (prev + cum)/2.0 else x
        slack = p * fudge + (converted if c else 0.0)
        res.ambiguous = (cum < p or cum - p <= slack) or (x != base and p - prev <= slack)
    else:
        x2 = lim
        diff2 = hypergeometric_pdf(x2, r, n, N)
        if diff2 == 0.0:
            x2 = (x2 - 1) & 0xffffffffffffffff
            log_pdf2 = lgamma_4(float(n + 1)) + lgamma_4(float(r + 1)) + lgamma_4(float((((N - n) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) + lgamma_4(float((((N - r) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - lgamma_4(float(N + 1)) - lgamma_4(float(x2 + 1)) - lgamma_4(float((((n - x2) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - lgamma_4(float((((r - x2) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - lgamma_4(float((((((((N - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) + x2) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff))
            while log_pdf2 < log_min_value():
                log_pdf2 += _log(float(x2)) - _log(float((((n - x2) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) - _log(float((((r - x2) & 0xffffffffffffffff) + 1) & 0xffffffffffffffff)) + _log(float((((((N - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) + x2) & 0xffffffffffffffff))
                x2 = (x2 - 1) & 0xffffffffffffffff
            diff2 = hypergeometric_pdf(x2, r, n, N)
        cum2 = 0.0
        while cum2 + diff2 <= q and x2 > base:
            cum2 += diff2
            diff2 = _div(float(x2) * float((((N + x2 - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) * diff2, float((1 + n - x2) & 0xffffffffffffffff) * float((1 + r - x2) & 0xffffffffffffffff)) if diff2 > 1.7800590868057611e-307 else hypergeometric_pdf((x2 - 1) & 0xffffffffffffffff, r, n, N)
            x2 = (x2 - 1) & 0xffffffffffffffff
        next_ = cum2 + diff2
        res.up = x2
        res.nearest = (x2 - 1) & 0xffffffffffffffff if x2 != base and q > cum2 + diff2/2.0 else x2
        slack2 = q * fudge + (0.0 if c else converted)
        res.ambiguous = q - cum2 <= slack2 or (x2 != base and next_ - q <= slack2)
    return res
def hypergeometric_quantile(p, q, c, r, n, N):
    return hypergeometric_quantile_imp(p, q, c, 2.220446049250313e-16, r, n, N)

# names of other modules; imported last because the modules refer to each other
from ...distributions.detail.hypergeometric_pdf import hypergeometric_pdf
from ...special_functions.gamma import lgamma_4
from ...tools.precision import log_min_value
