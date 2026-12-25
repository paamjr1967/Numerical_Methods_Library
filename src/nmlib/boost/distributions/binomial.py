"""binomial

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2007.

Translated from boost/math/distributions/binomial.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

function = 'boost::math::binomial_distribution<%1%>::find_lower_bound_on_p'
function_2 = 'boost::math::binomial_distribution<%1%>::find_upper_bound_on_p'
function_3 = 'boost::math::binomial_distribution<%1%>::find_minimum_number_of_trials'
function_4 = 'boost::math::binomial_distribution<%1%>::find_maximum_number_of_trials'
def check_N(function, N, result):
    if N < 0.0 or not _isfinite(N):
        result[0][result[1]] = _raise_domain_error(function, 'Number of Trials argument is %1%, but must be >= 0 !', N)
        return False
    return True
def check_success_fraction_2(function, p, result):
    if (p < 0.0 or p > 1.0) or not _isfinite(p):
        result[0][result[1]] = _raise_domain_error(function, 'Success fraction argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
def check_dist_6(function, N, p, result):
    return check_success_fraction_2(function, p, result) and check_N(function, N, result)
def check_dist_and_k_2(function, N, p, k, result):
    if int(check_dist_6(function, N, p, result)) == 0:
        return False
    if k < 0.0 or not _isfinite(k):
        result[0][result[1]] = _raise_domain_error(function, 'Number of Successes argument is %1%, but must be >= 0 !', k)
        return False
    if k > N:
        result[0][result[1]] = _raise_domain_error(function, 'Number of Successes argument is %1%, but must be <= Number of Trials !', k)
        return False
    return True
def check_dist_and_prob_4(function, N, p, prob, result):
    if not (check_dist_6(function, N, p, result) and check_probability(function, prob, result)):
        return False
    return True
def inverse_binomial_cornish_fisher(n, sf, p, q):
    m = n * sf
    sigma = _sqrt(n * sf * (1.0 - sf))
    sk = _div(1.0 - 2.0 * sf, sigma)
    x = erfc_inv(2.0 * q if p > q else 2.0 * p) * 1.4142135623730951
    if p < 0.5:
        x = -x
    x2 = x * x
    w = x + (sk * (x2 - 1.0))/6.0
    w = m + sigma * w
    if w < 2.2250738585072014e-308:
        return _sqrt(2.2250738585072014e-308)
    if w > n:
        return n
    return w
def quantile_imp_binomial(dist, p, q, comp):
    result = [0.0]
    trials = dist.trials()
    success_fraction = dist.success_fraction()
    if 0 == int(check_dist_and_prob_4('boost::math::quantile(binomial_distribution<%1%> const&, %1%)', trials, success_fraction, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return 0.0
    if q == 0.0 or success_fraction == 1.0:
        return trials
    if q >= cdf_binomial_complement(complement(dist, 0.0)) if comp else p <= cdf_binomial(dist, 0.0):
        return 0.0
    guess = inverse_binomial_cornish_fisher(trials, success_fraction, p, q)
    factor = 8.0
    if trials > 100.0:
        factor = 1.0099999904632568
    elif (trials > 10.0 and trials - 1.0 > guess) and guess > 3.0:
        factor = 1.149999976158142
    elif trials < 10.0:
        if guess > trials/64.0:
            guess = trials/4.0
            factor = 2.0
        else:
            guess = trials/1024.0
    else:
        factor = 2.0
    max_iter = [200]
    result[0] = inverse_discrete_quantile_binomial(dist, q if comp else p, comp, guess, factor, 1.0, (max_iter, 0))
    return result[0]
class binomial_distribution():
    def __init__(self):
        self.m_n = 0.0
        self.m_p = 0.0
    def init(self, n, p):
        self.m_n = n
        self.m_p = p
        r = [0.0]
        check_dist_6('boost::math::binomial_distribution<%1%>::binomial_distribution', self.m_n, self.m_p, (r, 0))
        return self
    def success_fraction(self):
        return self.m_p
    def trials(self):
        return self.m_n
def binomial_distribution_find_lower_bound_on_p(trials, successes, probability, t):
    result = [0.0]
    if not (check_dist_and_k_2(function, trials, 0.0, successes, (result, 0)) and check_dist_and_prob_4(function, trials, 0.0, probability, (result, 0))):
        return result[0]
    if successes == 0.0:
        return 0.0
    return ibeta_inv(successes, trials - successes + 1.0, probability, None) if t == 0 else ibeta_inv(successes + 0.5, trials - successes + 0.5, probability, None)
def binomial_distribution_find_upper_bound_on_p(trials, successes, probability, t):
    result = [0.0]
    if not (check_dist_and_k_2(function_2, trials, 0.0, successes, (result, 0)) and check_dist_and_prob_4(function_2, trials, 0.0, probability, (result, 0))):
        return result[0]
    if trials == successes:
        return 1.0
    return ibetac_inv(successes + 1.0, trials - successes, probability, None) if t == 0 else ibetac_inv(successes + 0.5, trials - successes + 0.5, probability, None)
def binomial_distribution_find_minimum_number_of_trials(k, p, alpha):
    result = [0.0]
    if not (check_dist_and_k_2(function_3, k, p, k, (result, 0)) and check_dist_and_prob_4(function_3, k, p, alpha, (result, 0))):
        return result[0]
    result[0] = ibetac_invb(k + 1.0, p, alpha)
    return result[0] + k
def binomial_distribution_find_maximum_number_of_trials(k, p, alpha):
    result = [0.0]
    if not (check_dist_and_k_2(function_4, k, p, k, (result, 0)) and check_dist_and_prob_4(function_4, k, p, alpha, (result, 0))):
        return result[0]
    result[0] = ibeta_invb(k + 1.0, p, alpha)
    return result[0] + k
def support_binomial(dist):
    return [0.0, dist.trials()]
def mean_binomial(dist):
    return dist.trials() * dist.success_fraction()
def variance_binomial(dist):
    return dist.trials() * dist.success_fraction() * (1.0 - dist.success_fraction())
def pdf_binomial(dist, k):
    n = dist.trials()
    result = [0.0]
    if 0 == int(check_dist_and_k_2('boost::math::pdf(binomial_distribution<%1%> const&, %1%)', n, dist.success_fraction(), k, (result, 0))):
        return result[0]
    if dist.success_fraction() == 0.0:
        return float(1 if k == 0.0 else 0)
    if dist.success_fraction() == 1.0:
        return float(1 if k == n else 0)
    if n == 0.0:
        return 1.0
    if k == n:
        return _pow(dist.success_fraction(), k)
    return _div(ibeta_derivative(k + 1.0, n - k + 1.0, dist.success_fraction()), n + 1.0)
def cdf_binomial(dist, k):
    n = dist.trials()
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_2('boost::math::cdf(binomial_distribution<%1%> const&, %1%)', n, p, k, (result, 0))):
        return result[0]
    if k == n:
        return 1.0
    if p == 0.0:
        return 1.0
    if p == 1.0:
        return 0.0
    return ibetac(k + 1.0, n - k, p)
def cdf_binomial_complement(c):
    k = c.param
    dist = c.dist
    n = dist.trials()
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_2('boost::math::cdf(binomial_distribution<%1%> const&, %1%)', n, p, k, (result, 0))):
        return result[0]
    if k == n:
        return 0.0
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return 1.0
    return ibeta(k + 1.0, n - k, p)
def logcdf_binomial(dist, k):
    n = dist.trials()
    p = dist.success_fraction()
    result = [0.0]
    if 0 == int(check_dist_and_k_2('boost::math::logcdf(binomial_distribution<%1%> const&, %1%)', n, p, k, (result, 0))):
        return result[0]
    if k == n or p == 0.0:
        return 0.0
    if p == 1.0:
        return _log(0.0)
    return libetac(k + 1.0, n - k, p)
def quantile_binomial(dist, p):
    return quantile_imp_binomial(dist, p, 1.0 - p, False)
def quantile_binomial_complement(c):
    return quantile_imp_binomial(c.dist, 1.0 - c.param, c.param, True)
def mode_binomial(dist):
    p = dist.success_fraction()
    n = dist.trials()
    return _floor(p * (n + 1.0))
def median_binomial(dist):
    p = dist.success_fraction()
    n = dist.trials()
    return _floor(p * n)
def skewness_binomial(dist):
    p = dist.success_fraction()
    n = dist.trials()
    return _div(1.0 - 2.0 * p, _sqrt(n * p * (1.0 - p)))
def kurtosis_binomial(dist):
    p = dist.success_fraction()
    n = dist.trials()
    return 3.0 - _div(6.0, n) + _div(1.0, n * p * (1.0 - p))
def kurtosis_excess_binomial(dist):
    p = dist.success_fraction()
    q = 1.0 - p
    n = dist.trials()
    return _div(1.0 - 6.0 * p * q, n * p * q)

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_probability
from ..distributions.detail.inv_discrete_quantile import inverse_discrete_quantile_binomial
from ..special_functions.beta import ibeta, ibeta_derivative, ibetac, libetac
from ..special_functions.detail.erf_inv import erfc_inv
from ..special_functions.detail.ibeta_inv_ab import ibeta_invb, ibetac_invb
from ..special_functions.detail.ibeta_inverse import ibeta_inv, ibetac_inv
