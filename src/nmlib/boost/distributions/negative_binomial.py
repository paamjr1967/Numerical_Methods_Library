"""negative_binomial

Copyright Paul A. Bristow 2007.
Copyright John Maddock 2007.

Translated from boost/math/distributions/negative_binomial.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_successes(function, r, result):
    if not _isfinite(r) or r <= 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Number of successes argument is %1%, but must be > 0 !', r)
        return False
    return True
def check_success_fraction_4(function, p, result):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        result[0][result[1]] = _raise_domain_error(function, 'Success fraction argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
def check_dist_9(function, r, p, result):
    return check_success_fraction_4(function, p, result) and check_successes(function, r, result)
def check_dist_and_k_4(function, r, p, k, result):
    if int(check_dist_9(function, r, p, result)) == 0:
        return False
    if not _isfinite(k) or k < 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Number of failures argument is %1%, but must be >= 0 !', k)
        return False
    return True
def check_dist_and_prob_6(function, r, p, prob, result):
    if int(check_dist_9(function, r, p, result) and check_probability(function, prob, result)) == 0:
        return False
    return True
class negative_binomial_distribution():
    def __init__(self):
        self.m_r = 0.0
        self.m_p = 0.0
    def init(self, r, p):
        self.m_r = r
        self.m_p = p
        result = [0.0]
        check_dist_9('negative_binomial_distribution<%1%>::negative_binomial_distribution', self.m_r, self.m_p, (result, 0))
        return self
    def success_fraction(self):
        return self.m_p
    def successes(self):
        return self.m_r
def negative_binomial_distribution_find_lower_bound_on_p(trials, successes, alpha):
    function = 'boost::math::negative_binomial<%1%>::find_lower_bound_on_p'
    result = [0.0]
    failures = trials - successes
    if 0 == int(check_probability(function, alpha, (result, 0))) and check_dist_and_k_4(function, successes, 0.0, failures, (result, 0)):
        return result[0]
    return ibeta_inv(successes, failures + 1.0, alpha, None)
def negative_binomial_distribution_find_upper_bound_on_p(trials, successes, alpha):
    function = 'boost::math::negative_binomial<%1%>::find_upper_bound_on_p'
    result = [0.0]
    failures = trials - successes
    if 0 == int(check_dist_and_k_4(function, successes, 0.0, failures, (result, 0))) and check_probability(function, alpha, (result, 0)):
        return result[0]
    if failures == 0.0:
        return 1.0
    return ibetac_inv(successes, failures, alpha, None)
def support_negative_binomial(_a):
    return [0.0, 1.7976931348623157e+308]
def mean_negative_binomial(dist):
    return _div(dist.successes() * (1.0 - dist.success_fraction()), dist.success_fraction())
def mode_negative_binomial(dist):
    return _floor(_div((dist.successes() - 1.0) * (1.0 - dist.success_fraction()), dist.success_fraction()))
def skewness_negative_binomial(dist):
    p = dist.success_fraction()
    r = dist.successes()
    return _div(2.0 - p, _sqrt(r * (1.0 - p)))
def kurtosis_negative_binomial(dist):
    p = dist.success_fraction()
    r = dist.successes()
    return 3.0 + _div(6.0, r) + _div(p * p, r * (1.0 - p))
def kurtosis_excess_negative_binomial(dist):
    p = dist.success_fraction()
    r = dist.successes()
    return _div(6.0 - p * (6.0 - p), r * (1.0 - p))
def variance_negative_binomial(dist):
    return _div(dist.successes() * (1.0 - dist.success_fraction()), dist.success_fraction() * dist.success_fraction())
def pdf_negative_binomial(dist, k):
    function = 'boost::math::pdf(const negative_binomial_distribution<%1%>&, %1%)'
    r = dist.successes()
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_4(function, r, dist.success_fraction(), k, (result, 0))):
        return result[0]
    result[0] = _div(p, r + k) * ibeta_derivative(r, k + 1.0, p)
    return result[0]
def cdf_negative_binomial(dist, k):
    function = 'boost::math::cdf(const negative_binomial_distribution<%1%>&, %1%)'
    p = dist.success_fraction()
    r = dist.successes()
    result = [0.0]
    if 0 == int(check_dist_and_k_4(function, r, dist.success_fraction(), k, (result, 0))):
        return result[0]
    probability = ibeta(r, k + 1.0, p)
    return probability
def cdf_negative_binomial_complement(c):
    function = 'boost::math::cdf(const negative_binomial_distribution<%1%>&, %1%)'
    k = c.param
    dist = c.dist
    p = dist.success_fraction()
    r = dist.successes()
    result = [0.0]
    if 0 == int(check_dist_and_k_4(function, r, p, k, (result, 0))):
        return result[0]
    probability = ibetac(r, k + 1.0, p)
    return probability
def logcdf_negative_binomial(dist, k):
    function = 'boost::math::logcdf(const negative_binomial_distribution<%1%>&, %1%)'
    p = dist.success_fraction()
    r = dist.successes()
    result = [0.0]
    if 0 == int(check_dist_and_k_4(function, r, p, k, (result, 0))):
        return result[0]
    return libeta(r, k + 1.0, p)
def quantile_negative_binomial(dist, P):
    function = 'boost::math::quantile(const negative_binomial_distribution<%1%>&, %1%)'
    p = dist.success_fraction()
    r = dist.successes()
    result = [0.0]
    if 0 == int(check_dist_and_prob_6(function, r, p, P, (result, 0))):
        return result[0]
    if P == 1.0:
        result[0] = _raise_overflow_error(function, 'Probability argument is 1, which implies infinite failures !')
        return result[0]
    if P == 0.0:
        return 0.0
    if P <= cdf_negative_binomial(dist, 0.0):
        return 0.0
    if p == 0.0:
        result[0] = _raise_overflow_error(function, 'Success fraction is 0, which implies infinite failures !')
        return result[0]
    guess = 0.0
    factor = 5.0
    if r * r * r * P * p > 0.005:
        guess = inverse_negative_binomial_cornish_fisher(r, p, 1.0 - p, P, 1.0 - P)
    if guess < 10.0:
        guess = min(r * 2.0, 10.0)
    else:
        factor = 2.0 if 1.0 - P < _sqrt(2.220446049250313e-16) else (1.2000000476837158 if guess < 20.0 else 1.100000023841858)
    max_iter = [200]
    return inverse_discrete_quantile_negative_binomial(dist, P, False, guess, factor, 1.0, (max_iter, 0))
def quantile_negative_binomial_complement(c):
    function = 'boost::math::quantile(const negative_binomial_distribution<%1%>&, %1%)'
    Q = c.param
    dist = c.dist
    p = dist.success_fraction()
    r = dist.successes()
    result = [0.0]
    if 0 == int(check_dist_and_prob_6(function, r, p, Q, (result, 0))):
        return result[0]
    if Q == 1.0:
        return 0.0
    if Q == 0.0:
        result[0] = _raise_overflow_error(function, 'Probability argument complement is 0, which implies infinite failures !')
        return result[0]
    if Q >= cdf_negative_binomial_complement(complement(dist, 0.0)):
        return 0.0
    if p == 0.0:
        result[0] = _raise_overflow_error(function, 'Success fraction is 0, which implies infinite failures !')
        return result[0]
    guess = 0.0
    factor = 5.0
    if r * r * r * (1.0 - Q) * p > 0.005:
        guess = inverse_negative_binomial_cornish_fisher(r, p, 1.0 - p, 1.0 - Q, Q)
    if guess < 10.0:
        guess = min(r * 2.0, 10.0)
    else:
        factor = 2.0 if Q < _sqrt(2.220446049250313e-16) else (1.2000000476837158 if guess < 20.0 else 1.100000023841858)
    max_iter = [200]
    return inverse_discrete_quantile_negative_binomial(dist, Q, True, guess, factor, 1.0, (max_iter, 0))

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_probability
from ..distributions.detail.inv_discrete_quantile import inverse_discrete_quantile_negative_binomial
from ..special_functions.beta import ibeta, ibeta_derivative, ibetac, libeta
from ..special_functions.detail.ibeta_inv_ab import inverse_negative_binomial_cornish_fisher
from ..special_functions.detail.ibeta_inverse import ibeta_inv, ibetac_inv
