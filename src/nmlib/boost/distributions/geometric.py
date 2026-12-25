"""geometric

Copyright John Maddock 2010.
Copyright Paul A. Bristow 2010.

Translated from boost/math/distributions/geometric.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_success_fraction_3(function, p, result):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        result[0][result[1]] = _raise_domain_error(function, 'Success fraction argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
def check_dist_7(function, p, result):
    return check_success_fraction_3(function, p, result)
def check_dist_and_k_3(function, p, k, result):
    if int(check_dist_7(function, p, result)) == 0:
        return False
    if not _isfinite(k) or k < 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Number of failures argument is %1%, but must be >= 0 !', k)
        return False
    return True
def check_dist_and_prob_5(function, p, prob, result):
    if int(check_dist_7(function, p, result) and check_probability(function, prob, result)) == 0:
        return False
    return True
class geometric_distribution():
    def __init__(self):
        self.m_p = 0.0
    def init(self, p):
        self.m_p = p
        result = [0.0]
        check_dist_7('geometric_distribution<%1%>::geometric_distribution', self.m_p, (result, 0))
        return self
    def success_fraction(self):
        return self.m_p
def geometric_distribution_find_lower_bound_on_p(trials, alpha):
    function = 'boost::math::geometric<%1%>::find_lower_bound_on_p'
    result = [0.0]
    successes = 1.0
    failures = trials - successes
    if 0 == int(check_probability(function, alpha, (result, 0))) and check_dist_and_k_3(function, 0.0, failures, (result, 0)):
        return result[0]
    return ibeta_inv(successes, failures + 1.0, alpha, None)
def geometric_distribution_find_upper_bound_on_p(trials, alpha):
    function = 'boost::math::geometric<%1%>::find_upper_bound_on_p'
    result = [0.0]
    successes = 1.0
    failures = trials - successes
    if 0 == int(check_dist_and_k_3(function, 0.0, failures, (result, 0))) and check_probability(function, alpha, (result, 0)):
        return result[0]
    if failures == 0.0:
        return 1.0
    return ibetac_inv(successes, failures, alpha, None)
def support_geometric(_a):
    return [0.0, 1.7976931348623157e+308]
def mean_geometric(dist):
    return _div(1.0 - dist.success_fraction(), dist.success_fraction())
def mode_geometric(_a):
    return 0.0
def variance_geometric(dist):
    return _div(1.0 - dist.success_fraction(), dist.success_fraction() * dist.success_fraction())
def skewness_geometric(dist):
    p = dist.success_fraction()
    return _div(2.0 - p, _sqrt(1.0 - p))
def kurtosis_geometric(dist):
    p = dist.success_fraction()
    return 3.0 + _div(p * p - 6.0 * p + 6.0, 1.0 - p)
def kurtosis_excess_geometric(dist):
    p = dist.success_fraction()
    return _div(p * p - 6.0 * p + 6.0, 1.0 - p)
def pdf_geometric(dist, k):
    function = 'boost::math::pdf(const geometric_distribution<%1%>&, %1%)'
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_3(function, p, k, (result, 0))):
        return result[0]
    if k == 0.0:
        return p
    q = 1.0 - p
    result[0] = p * _pow(q, k)
    return result[0]
def cdf_geometric(dist, k):
    function = 'boost::math::cdf(const geometric_distribution<%1%>&, %1%)'
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_3(function, p, k, (result, 0))):
        return result[0]
    if k == 0.0:
        return p
    z = log1p(-p) * (k + 1.0)
    probability = -expm1(z)
    return probability
def logcdf_geometric(dist, k):
    function = 'boost::math::logcdf(const geometric_distribution<%1%>&, %1%)'
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_3(function, p, k, (result, 0))):
        return -_inf
    if k == 0.0:
        return _log(p)
    z = log1p(-p) * (k + 1.0)
    return log1p(-_exp(z))
def cdf_geometric_complement(c):
    function = 'boost::math::cdf(const geometric_distribution<%1%>&, %1%)'
    k = c.param
    dist = c.dist
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_3(function, p, k, (result, 0))):
        return result[0]
    z = log1p(-p) * (k + 1.0)
    probability = _exp(z)
    return probability
def quantile_geometric(dist, x):
    function = 'boost::math::quantile(const geometric_distribution<%1%>&, %1%)'
    success_fraction = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_prob_5(function, success_fraction, x, (result, 0))):
        return result[0]
    if x == 1.0:
        result[0] = _raise_overflow_error(function, 'Probability argument is 1, which implies infinite failures !')
        return result[0]
    if x == 0.0:
        return 0.0
    if x <= cdf_geometric(dist, 0.0):
        return 0.0
    if x == 1.0:
        return 0.0
    result[0] = _div(log1p(-x), log1p(-success_fraction)) - 1.0
    return round_discrete_quantile_geometric(dist, result[0], x, False)
def quantile_geometric_complement(c):
    function = 'boost::math::quantile(const geometric_distribution<%1%>&, %1%)'
    x = c.param
    dist = c.dist
    success_fraction = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_prob_5(function, success_fraction, x, (result, 0))):
        return result[0]
    if x == 1.0:
        return 0.0
    if x >= cdf_geometric_complement(complement(dist, 0.0)):
        return 0.0
    if x == 0.0:
        result[0] = _raise_overflow_error(function, 'Probability argument complement is 0, which implies infinite failures !')
        return result[0]
    result[0] = _div(_log(x), log1p(-success_fraction)) - 1.0
    return round_discrete_quantile_geometric(dist, result[0], x, True)

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_probability
from ..distributions.detail.inv_discrete_quantile import round_discrete_quantile_geometric
from ..special_functions.detail.ibeta_inverse import ibeta_inv, ibetac_inv
from ..special_functions.expm1 import expm1
from ..special_functions.log1p import log1p
