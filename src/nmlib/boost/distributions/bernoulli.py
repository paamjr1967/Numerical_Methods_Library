"""bernoulli

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2007.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/bernoulli.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_success_fraction(function, p, result):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        result[0][result[1]] = _raise_domain_error(function, 'Success fraction argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
def check_dist_2(function, p, result):
    return check_success_fraction(function, p, result)
def check_dist_3(_a, _a2, _a3):
    return True
def check_dist_4(function, p, result):
    return check_dist_2(function, p, result)
def check_dist_and_k(function, p, k, result):
    if int(check_dist_3(function, p, result)) == 0:
        return False
    if not _isfinite(k) or not (k == 0.0 or k == 1.0):
        result[0][result[1]] = _raise_domain_error(function, 'Number of successes argument is %1%, but must be 0 or 1 !', k)
        return False
    return True
def check_dist_and_prob_2(function, p, prob, result):
    if int(check_dist_3(function, p, result) and check_probability(function, prob, result)) == 0:
        return False
    return True
class bernoulli_distribution():
    def __init__(self):
        self.m_p = 0.0
    def init(self, p):
        self.m_p = p
        result = [0.0]
        check_dist_4('boost::math::bernoulli_distribution<%1%>::bernoulli_distribution', self.m_p, (result, 0))
        return self
    def success_fraction(self):
        return self.m_p
def support_bernoulli(_a):
    return [0.0, 1.0]
def mean_bernoulli(dist):
    return dist.success_fraction()
def variance_bernoulli(dist):
    return dist.success_fraction() * (1.0 - dist.success_fraction())
def pdf_bernoulli(dist, k):
    result = [0.0]
    if 0 == int(check_dist_and_k('boost::math::pdf(bernoulli_distribution<%1%>, %1%)', dist.success_fraction(), k, (result, 0))):
        return result[0]
    if k == 0.0:
        return 1.0 - dist.success_fraction()
    return dist.success_fraction()
def cdf_bernoulli(dist, k):
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k('boost::math::cdf(bernoulli_distribution<%1%>, %1%)', p, k, (result, 0))):
        return result[0]
    if k == 0.0:
        return 1.0 - p
    return 1.0
def cdf_bernoulli_complement(c):
    k = c.param
    dist = c.dist
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k('boost::math::cdf(bernoulli_distribution<%1%>, %1%)', p, k, (result, 0))):
        return result[0]
    if k == 0.0:
        return p
    return 0.0
def quantile_bernoulli(dist, p):
    result = [0.0]
    if 0 == int(check_dist_and_prob_2('boost::math::quantile(bernoulli_distribution<%1%>, %1%)', dist.success_fraction(), p, (result, 0))):
        return result[0]
    if p <= cdf_bernoulli(dist, 0.0):
        return 0.0
    return 1.0
def quantile_bernoulli_complement(c):
    q = c.param
    dist = c.dist
    result = [0.0]
    if 0 == int(check_dist_and_prob_2('boost::math::quantile(bernoulli_distribution<%1%>, %1%)', dist.success_fraction(), q, (result, 0))):
        return result[0]
    if q >= cdf_bernoulli_complement(complement(dist, 0.0)):
        return 0.0
    return 1.0
def mode_bernoulli(dist):
    return float(0 if dist.success_fraction() <= 0.5 else 1)
def skewness_bernoulli(dist):
    p = dist.success_fraction()
    return _div(1.0 - 2.0 * p, _sqrt(p * (1.0 - p)))
def kurtosis_excess_bernoulli(dist):
    p = dist.success_fraction()
    return _div(1.0, 1.0 - p) + _div(1.0, p) - 6.0
def kurtosis_bernoulli(dist):
    p = dist.success_fraction()
    return _div(1.0, 1.0 - p) + _div(1.0, p) - 6.0 + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_probability
