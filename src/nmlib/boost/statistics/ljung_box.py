"""ljung_box

(C) Copyright Nick Thompson 2019.

Translated from boost/math/statistics/ljung_box.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def ljung_box(begin, end, lags, fit_dof):
    n = end[1] - begin[1]
    if lags >= n:
        raise _domain_error('Number of lags must be < number of elements in array.')
    if lags == -1:
        lags = _i64(_ceil(_log(float(n))))
    if lags <= 0:
        raise _domain_error('Must have at least one lag.')
    mu = mean_3(begin, end)
    r = [0.0]*((lags + 1) & 0xffffffffffffffff)
    for i in range(len(r)):
        it = _padd(begin, _s64(i))
        while it[1] != end[1]:
            ak = it[0][it[1]] - mu
            akml = (_t1 := _padd(it, -_s64(i)))[0][_t1[1]] - mu
            r[i] += ak * akml
            it = (it[0], it[1] + 1)
    Q = 0.0
    for k in range(1, len(r)):
        Q += _div(r[k] * r[k], r[0] * r[0] * float(((n & 0xffffffffffffffff) - k) & 0xffffffffffffffff))
    Q *= float(n * (n + 2))
    chi = chi_squared_distribution_2(float(lags - fit_dof))
    pvalue = 1.0 - cdf_chi_squared_2(chi, Q)
    return [Q, pvalue]
def ljung_box_2(v, lags, fit_dof):
    return ljung_box((v, 0), (v, len(v)), lags, fit_dof)

# names of other modules; imported last because the modules refer to each other
from ..distributions.chi_squared import cdf_chi_squared_2, chi_squared_distribution_2
from ..statistics.univariate_statistics import mean_3
