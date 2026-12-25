"""anderson_darling

Copyright Nick Thompson, 2019

Translated from boost/math/statistics/anderson_darling.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def anderson_darling_normality_statistic(v, mu, sd):
    if _isnan(mu):
        mu = mean_4(v)
    if _isnan(sd):
        sd = _sqrt(sample_variance_2(v))
    inv_var_scale = _div(1.0, sd * _sqrt(2.0))
    s0 = (v[0] - mu) * inv_var_scale
    erfcs0 = erfc(s0)
    if erfcs0 <= 0.0:
        return _inf
    left_tail = -1.0 + _log(2.0)
    sf = (v[len(v) - 1] - mu) * inv_var_scale
    erfcmsf = erfc(-sf)
    if erfcmsf == 0.0:
        return _inf
    right_tail = _log(_div(2.0, erfcmsf))
    integrals = 0.0
    N = _s64(len(v))
    for i in range(N - 1):
        if v[i] > v[i + 1]:
            raise _domain_error('Input data must be sorted in increasing order v[0] <= v[1] <= . . .  <= v[n-1]')
        k = _div(float(i + 1), float(N))
        s1 = (v[i + 1] - mu) * inv_var_scale
        erfcs1 = erfc(s1)
        term = k * (k * _log(_div(erfcs0 * (-2.0 + erfcs1), erfcs1 * (-2.0 + erfcs0))) + 2.0 * _log(_div(erfcs1, erfcs0)))
        integrals += term
        s0 = s1
        erfcs0 = erfcs1
    integrals -= _log(erfcs0)
    return float(len(v)) * (left_tail + right_tail + integrals)

# names of other modules; imported last because the modules refer to each other
from ..special_functions.erf import erfc
from ..statistics.univariate_statistics import mean_4, sample_variance_2
