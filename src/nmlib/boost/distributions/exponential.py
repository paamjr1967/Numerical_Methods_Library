"""exponential

Copyright John Maddock 2006.
Copyright Matt Borland 2024

Translated from boost/math/distributions/exponential.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf, _isnan

def verify_lambda(function, l, presult):
    if l <= 0.0 or not _isfinite(l):
        presult[0][presult[1]] = _raise_domain_error(function, 'The scale parameter "lambda" must be > 0, but was: %1%.', l)
        return False
    return True
def verify_exp_x(function, x, presult):
    if x < 0.0 or _isnan(x):
        presult[0][presult[1]] = _raise_domain_error(function, 'The random variable must be >= 0, but was: %1%.', x)
        return False
    return True
class exponential_distribution():
    def __init__(self):
        self.m_lambda = 0.0
    def init(self, l_lambda):
        self.m_lambda = l_lambda
        err = [0.0]
        verify_lambda('boost::math::exponential_distribution<%1%>::exponential_distribution', l_lambda, (err, 0))
        return self
    def lambda_(self):
        return self.m_lambda
def support_exponential(_a):
    return [2.2250738585072014e-308, 1.7976931348623157e+308]
def pdf_exponential(dist, x):
    function = 'boost::math::pdf(const exponential_distribution<%1%>&, %1%)'
    lambda_ = dist.lambda_()
    result = [0.0]
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    if 0 == int(verify_exp_x(function, x, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    result[0] = lambda_ * _exp(-lambda_ * x)
    return result[0]
def logpdf_exponential(dist, x):
    function = 'boost::math::logpdf(const exponential_distribution<%1%>&, %1%)'
    lambda_ = dist.lambda_()
    result = [-_inf]
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    if 0 == int(verify_exp_x(function, x, (result, 0))):
        return result[0]
    result[0] = _log(lambda_) - lambda_ * x
    return result[0]
def cdf_exponential(dist, x):
    function = 'boost::math::cdf(const exponential_distribution<%1%>&, %1%)'
    result = [0.0]
    lambda_ = dist.lambda_()
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    if 0 == int(verify_exp_x(function, x, (result, 0))):
        return result[0]
    result[0] = -expm1(-x * lambda_)
    return result[0]
def logcdf_exponential(dist, x):
    function = 'boost::math::logcdf(const exponential_distribution<%1%>&, %1%)'
    result = [0.0]
    lambda_ = dist.lambda_()
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    if 0 == int(verify_exp_x(function, x, (result, 0))):
        return result[0]
    result[0] = log1p(-_exp(-x * lambda_))
    return result[0]
def quantile_exponential(dist, p):
    function = 'boost::math::quantile(const exponential_distribution<%1%>&, %1%)'
    result = [0.0]
    lambda_ = dist.lambda_()
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = _div(-log1p(-p), lambda_)
    return result[0]
def cdf_exponential_complement(c):
    function = 'boost::math::cdf(const exponential_distribution<%1%>&, %1%)'
    result = [0.0]
    lambda_ = c.dist.lambda_()
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    if 0 == int(verify_exp_x(function, c.param, (result, 0))):
        return result[0]
    if c.param >= 1.7976931348623157e+308:
        return 0.0
    result[0] = _exp(-c.param * lambda_)
    return result[0]
def quantile_exponential_complement(c):
    function = 'boost::math::quantile(const exponential_distribution<%1%>&, %1%)'
    result = [0.0]
    lambda_ = c.dist.lambda_()
    if 0 == int(verify_lambda(function, lambda_, (result, 0))):
        return result[0]
    q = c.param
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 1.0:
        return 0.0
    if q == 0.0:
        return _raise_overflow_error(function, None)
    result[0] = _div(-_log(q), lambda_)
    return result[0]
def mean_exponential(dist):
    result = [0.0]
    lambda_ = dist.lambda_()
    if 0 == int(verify_lambda('boost::math::mean(const exponential_distribution<%1%>&)', lambda_, (result, 0))):
        return result[0]
    return _div(1.0, lambda_)
def standard_deviation_exponential(dist):
    result = [0.0]
    lambda_ = dist.lambda_()
    if 0 == int(verify_lambda('boost::math::standard_deviation(const exponential_distribution<%1%>&)', lambda_, (result, 0))):
        return result[0]
    return _div(1.0, lambda_)
def mode_exponential(_a):
    return 0.0
def median_exponential(dist):
    return _div(0.6931471805599453, dist.lambda_())
def skewness_exponential(_a):
    return 2.0
def kurtosis_exponential(_a):
    return 9.0
def kurtosis_excess_exponential(_a):
    return 6.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability
from ..special_functions.expm1 import expm1
from ..special_functions.log1p import log1p
