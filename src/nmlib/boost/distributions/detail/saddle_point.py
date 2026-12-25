"""saddle_point

Copyright Nick Thompson, 2026.

Translated from boost/math/distributions/detail/saddle_point.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def stirlerr_series_converges(n):
    return n > float(2 * minimum_argument_for_bernoulli_recursion())
def stirlerr_series(n):
    return bernoulli_stirling_series(n)
def stirlerr(n):
    if stirlerr_series_converges(n):
        return stirlerr_series(n)
    target = float(2 * minimum_argument_for_bernoulli_recursion())
    steps = 1
    while not (n + float(steps) > target):
        steps += 1
    sum_ = stirlerr_series(n + float(steps))
    for j in range(steps - 1, 0 - 1, -1):
        z = n + float(j)
        sum_ += (z + 0.5) * log1pmx(_div(1.0, z)) + _div(1.0, 2.0 * z)
    return sum_
def bd0(mean, k):
    if abs(k - mean) < (k + mean)/2.0:
        v = _div(k - mean, k + mean)
        v2 = v * v
        sum_ = (k - mean) * v
        term = 2.0 * k * v
        max_iterations = 1000000
        for i in range(1, 1000001):
            term *= v2
            next_ = _div(term, float(2 * i + 1))
            sum_ += next_
            if abs(next_) <= abs(sum_) * 2.220446049250313e-16:
                return sum_
        return _raise_evaluation_error('boost::math::detail::bd0<%1%>(%1%, %1%)', 'Series did not converge, best approximation was %1%', sum_)
    return k * _log(_div(k, mean)) + mean - k
def bd0_ratio(k, a, b):
    kb = k * b
    diff = kb - a
    if abs(diff) < (kb + a)/2.0:
        v = _div(diff, kb + a)
        v2 = v * v
        sum_ = _div(diff, b) * v
        term = 2.0 * k * v
        max_iterations = 1000000
        for i in range(1, 1000001):
            term *= v2
            next_ = _div(term, float(2 * i + 1))
            sum_ += next_
            if abs(next_) <= abs(sum_) * 2.220446049250313e-16:
                return sum_
        return _raise_evaluation_error('boost::math::detail::bd0_ratio<%1%>(%1%, %1%, %1%)', 'Series did not converge, best approximation was %1%', sum_)
    return k * _log(_div(kb, a)) - _div(diff, b)
def log_binomial_pdf_saddle_point(x, n, p, q):
    if p == 0.0 or n == 0.0:
        return 0.0 if x == 0.0 else -1.7976931348623157e+308
    if q == 0.0:
        return 0.0 if x == n else -1.7976931348623157e+308
    if x == 0.0:
        return -bd0(n * q, n) - n * p if p < 0.1 else n * _log(q)
    if x == n:
        return -bd0(n * p, n) - n * q if q < 0.1 else n * _log(p)
    lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(n * p, x) - bd0(n * q, n - x)
    lf = _log(6.283185307179586) + _log(x) + log1p(_div(-x, n))
    return lc - lf/2.0

# names of other modules; imported last because the modules refer to each other
from ...special_functions.gamma import bernoulli_stirling_series, minimum_argument_for_bernoulli_recursion
from ...special_functions.log1p import log1p, log1pmx
