"""runs_test

Copyright Nick Thompson, 2019

Translated from boost/math/statistics/runs_test.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def runs_above_and_below_threshold(v, threshold):
    if len(v) <= 1:
        raise _domain_error('At least 2 samples are required to get number of runs.')
    nabove = 0
    nbelow = 0
    imin = 0
    while imin < len(v) and v[imin] == threshold:
        imin += 1
    if imin == len(v):
        return [_nan, 0.0]
    run_up = v[imin] > threshold
    if run_up:
        nabove += 1
    else:
        nbelow += 1
    runs = 1
    for i in range(imin + 1, len(v)):
        if v[i] == threshold:
            continue
        above = v[i] > threshold
        if above:
            nabove += 1
        else:
            nbelow += 1
        if int(run_up) == int(above):
            continue
        run_up = above
        runs += 1
    n = float(nabove + nbelow)
    expected_runs = 1.0 + _div(float(2 * nabove * nbelow), n)
    variance = _div(float(2 * nabove * nbelow) * (float(2 * nabove * nbelow) - n), n * n * (n - 1.0))
    if variance == 0.0:
        if float(runs) == expected_runs:
            statistic = 0.0
            pvalue = 1.0
            return [statistic, pvalue]
        return [_nan, 0.0]
    sd = _sqrt(variance)
    statistic2 = _div(float(runs) - expected_runs, sd)
    normal = normal_distribution_2(0.0, 1.0)
    pvalue2 = 2.0 * cdf_normal_2(normal, -abs(statistic2))
    return [statistic2, pvalue2]
def runs_above_and_below_median(v):
    w = _cp(v)
    median_v = median_2(w)
    return runs_above_and_below_threshold(v, median_v)

# names of other modules; imported last because the modules refer to each other
from ..distributions.normal import cdf_normal_2, normal_distribution_2
from ..statistics.univariate_statistics import median_2
