"""poisson

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2007.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/poisson.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_mean_NZ(function, mean, result):
    if not _isfinite(mean) or mean <= 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Mean argument is %1%, but must be > 0 !', mean)
        return False
    return True
def check_dist_10(function, mean, result):
    return check_mean_NZ(function, mean, result)
def check_k(function, k, result):
    if k < 0.0 or not _isfinite(k):
        result[0][result[1]] = _raise_domain_error(function, 'Number of events k argument is %1%, but must be >= 0 !', k)
        return False
    return True
def check_dist_and_k_5(function, mean, k, result):
    if int(check_dist_10(function, mean, result)) == 0 or int(check_k(function, k, result)) == 0:
        return False
    return True
def check_prob_3(function, p, result):
    if (not _isfinite(p) or p < 0.0) or p > 1.0:
        result[0][result[1]] = _raise_domain_error(function, 'Probability argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
class poisson_distribution():
    def __init__(self):
        self.m_l = 0.0
    def init(self, l_mean):
        self.m_l = l_mean
        r = [0.0]
        check_dist_10('boost::math::poisson_distribution<%1%>::poisson_distribution', self.m_l, (r, 0))
        return self
    def mean(self):
        return self.m_l
def support_poisson(_a):
    return [0.0, 1.7976931348623157e+308]
def mean_poisson(dist):
    return dist.mean()
def mode_poisson(dist):
    return _floor(dist.mean())
def variance_poisson(dist):
    return dist.mean()
def skewness_poisson(dist):
    return _div(1.0, _sqrt(dist.mean()))
def kurtosis_excess_poisson(dist):
    return _div(1.0, dist.mean())
def kurtosis_poisson(dist):
    return 3.0 + _div(1.0, dist.mean())
def pdf_poisson(dist, k):
    mean = dist.mean()
    result = [0.0]
    if 0 == int(check_dist_and_k_5('boost::math::pdf(const poisson_distribution<%1%>&, %1%)', mean, k, (result, 0))):
        return result[0]
    if mean == 0.0:
        return 0.0
    if k == 0.0:
        return _exp(-mean)
    return gamma_p_derivative(k + 1.0, mean)
def logpdf_poisson(dist, k):
    mean = dist.mean()
    result = [-_inf]
    if 0 == int(check_dist_and_k_5('boost::math::pdf(const poisson_distribution<%1%>&, %1%)', mean, k, (result, 0))):
        return result[0]
    if mean == 0.0:
        return _nan
    if k > 0.0 and mean > 0.0:
        if k <= float(2 * minimum_argument_for_bernoulli_recursion()):
            log_k_factorial = log1p(tgamma1pm1(k)) if k < 0.5 else lgamma_4(k + 1.0)
            return -log_k_factorial + k * _log(mean) - mean
        return -stirlerr_series(k) - bd0(mean, k) - _log(6.283185307179586 * k)/2.0
    result[0] = _log(pdf_poisson(dist, k))
    return result[0]
def cdf_poisson(dist, k):
    mean = dist.mean()
    result = [0.0]
    if 0 == int(check_dist_and_k_5('boost::math::cdf(const poisson_distribution<%1%>&, %1%)', mean, k, (result, 0))):
        return result[0]
    if mean == 0.0:
        return 0.0
    if k == 0.0:
        return _exp(-mean)
    return gamma_q(k + 1.0, mean)
def cdf_poisson_complement(c):
    k = c.param
    dist = c.dist
    mean = dist.mean()
    result = [0.0]
    if 0 == int(check_dist_and_k_5('boost::math::cdf(const poisson_distribution<%1%>&, %1%)', mean, k, (result, 0))):
        return result[0]
    if mean == 0.0:
        return 1.0
    if k == 0.0:
        return -expm1(-mean)
    return gamma_p(k + 1.0, mean)
def logcdf_poisson(dist, k):
    mean = dist.mean()
    result = [0.0]
    if 0 == int(check_dist_and_k_5('boost::math::logcdf(const poisson_distribution<%1%>&, %1%)', mean, k, (result, 0))):
        return result[0]
    if mean == 0.0:
        return _log(0.0)
    if k == 0.0:
        return -mean
    return lgamma_q(k + 1.0, mean)
def quantile_poisson(dist, p):
    function = 'boost::math::quantile(const poisson_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_prob_3(function, p, (result, 0))):
        return result[0]
    if dist.mean() == 0.0:
        if 0 == int(check_mean_NZ(function, dist.mean(), (result, 0))):
            return result[0]
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return _raise_overflow_error(function, None)
    max_iter = [200]
    guess = 0.0
    factor = 8.0
    z = dist.mean()
    if z < 1.0:
        guess = z
    else:
        guess = inverse_poisson_cornish_fisher(z, p, 1.0 - p)
    if z > 5.0:
        if z > 1000.0:
            factor = 1.0099999904632568
        elif z > 50.0:
            factor = 1.100000023841858
        elif guess > 10.0:
            factor = 1.25
        else:
            factor = 2.0
        if guess < 1.1:
            factor = 8.0
    return inverse_discrete_quantile_poisson(dist, p, False, guess, factor, 1.0, (max_iter, 0))
def quantile_poisson_complement(c):
    function = 'boost::math::quantile(complement(const poisson_distribution<%1%>&, %1%))'
    q = c.param
    dist = c.dist
    result = [0.0]
    if 0 == int(check_prob_3(function, q, (result, 0))):
        return result[0]
    if dist.mean() == 0.0:
        if 0 == int(check_mean_NZ(function, dist.mean(), (result, 0))):
            return result[0]
    if q == 0.0:
        return _raise_overflow_error(function, None)
    if q == 1.0:
        return 0.0
    max_iter = [200]
    guess = 0.0
    factor = 8.0
    z = dist.mean()
    if z < 1.0:
        guess = z
    else:
        guess = inverse_poisson_cornish_fisher(z, 1.0 - q, q)
    if z > 5.0:
        if z > 1000.0:
            factor = 1.0099999904632568
        elif z > 50.0:
            factor = 1.100000023841858
        elif guess > 10.0:
            factor = 1.25
        else:
            factor = 2.0
        if guess < 1.1:
            factor = 8.0
    return inverse_discrete_quantile_poisson(dist, q, True, guess, factor, 1.0, (max_iter, 0))

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.inv_discrete_quantile import inverse_discrete_quantile_poisson
from ..distributions.detail.saddle_point import bd0, stirlerr_series
from ..special_functions.detail.gamma_inva import inverse_poisson_cornish_fisher
from ..special_functions.expm1 import expm1
from ..special_functions.gamma import gamma_p, gamma_p_derivative, gamma_q, lgamma_4, lgamma_q, minimum_argument_for_bernoulli_recursion, tgamma1pm1
from ..special_functions.log1p import log1p
