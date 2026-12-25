"""lognormal

Copyright John Maddock 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/lognormal.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_lognormal_x(function, x, result):
    if x < 0.0 or not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'Random variate is %1% but must be >= 0 !', x)
        return False
    return True
class lognormal_distribution():
    def __init__(self):
        self.m_location = 0.0
        self.m_scale = 0.0
    def init(self, l_location, l_scale):
        self.m_location = l_location
        self.m_scale = l_scale
        result = [0.0]
        check_scale('boost::math::lognormal_distribution<%1%>::lognormal_distribution', l_scale, (result, 0))
        check_location('boost::math::lognormal_distribution<%1%>::lognormal_distribution', l_location, (result, 0))
        return self
    def location(self):
        return self.m_location
    def scale(self):
        return self.m_scale
def support_lognormal(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_lognormal(dist, x):
    mu = dist.location()
    sigma = dist.scale()
    function = 'boost::math::pdf(const lognormal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mu, (result, 0))):
        return result[0]
    if 0 == int(check_lognormal_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    exponent = _log(x) - mu
    exponent *= -exponent
    exponent = _div(exponent, 2.0 * sigma * sigma)
    result[0] = _exp(exponent)
    result[0] = _div(result[0], sigma * _sqrt(6.283185307179586) * x)
    return result[0]
def cdf_lognormal(dist, x):
    function = 'boost::math::cdf(const lognormal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, dist.scale(), (result, 0))):
        return result[0]
    if 0 == int(check_location(function, dist.location(), (result, 0))):
        return result[0]
    if 0 == int(check_lognormal_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    norm = normal_distribution().init(dist.location(), dist.scale())
    return cdf_normal(norm, _log(x))
def quantile_lognormal(dist, p):
    function = 'boost::math::quantile(const lognormal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, dist.scale(), (result, 0))):
        return result[0]
    if 0 == int(check_location(function, dist.location(), (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return _raise_overflow_error(function, None)
    norm = normal_distribution().init(dist.location(), dist.scale())
    return _exp(quantile_normal(norm, p))
def cdf_lognormal_complement(c):
    function = 'boost::math::cdf(const lognormal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, c.dist.scale(), (result, 0))):
        return result[0]
    if 0 == int(check_location(function, c.dist.location(), (result, 0))):
        return result[0]
    if 0 == int(check_lognormal_x(function, c.param, (result, 0))):
        return result[0]
    if c.param == 0.0:
        return 1.0
    norm = normal_distribution().init(c.dist.location(), c.dist.scale())
    return cdf_normal_complement(complement(norm, _log(c.param)))
def quantile_lognormal_complement(c):
    function = 'boost::math::quantile(const lognormal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, c.dist.scale(), (result, 0))):
        return result[0]
    if 0 == int(check_location(function, c.dist.location(), (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, c.param, (result, 0))):
        return result[0]
    if c.param == 1.0:
        return 0.0
    if c.param == 0.0:
        return _raise_overflow_error(function, None)
    norm = normal_distribution().init(c.dist.location(), c.dist.scale())
    return _exp(quantile_normal_complement(complement(norm, c.param)))
def mean_lognormal(dist):
    mu = dist.location()
    sigma = dist.scale()
    result = [0.0]
    if 0 == int(check_scale('boost::math::mean(const lognormal_distribution<%1%>&)', sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location('boost::math::mean(const lognormal_distribution<%1%>&)', mu, (result, 0))):
        return result[0]
    return _exp(mu + (sigma * sigma)/2.0)
def variance_lognormal(dist):
    mu = dist.location()
    sigma = dist.scale()
    result = [0.0]
    if 0 == int(check_scale('boost::math::variance(const lognormal_distribution<%1%>&)', sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location('boost::math::variance(const lognormal_distribution<%1%>&)', mu, (result, 0))):
        return result[0]
    return expm1(sigma * sigma) * _exp(2.0 * mu + sigma * sigma)
def mode_lognormal(dist):
    mu = dist.location()
    sigma = dist.scale()
    result = [0.0]
    if 0 == int(check_scale('boost::math::mode(const lognormal_distribution<%1%>&)', sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location('boost::math::mode(const lognormal_distribution<%1%>&)', mu, (result, 0))):
        return result[0]
    return _exp(mu - sigma * sigma)
def median_lognormal(dist):
    mu = dist.location()
    return _exp(mu)
def skewness_lognormal(dist):
    sigma = dist.scale()
    ss = sigma * sigma
    ess = _exp(ss)
    result = [0.0]
    if 0 == int(check_scale('boost::math::skewness(const lognormal_distribution<%1%>&)', sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location('boost::math::skewness(const lognormal_distribution<%1%>&)', dist.location(), (result, 0))):
        return result[0]
    return (ess + 2.0) * _sqrt(expm1(ss))
def kurtosis_lognormal(dist):
    sigma = dist.scale()
    ss = sigma * sigma
    result = [0.0]
    if 0 == int(check_scale('boost::math::kurtosis(const lognormal_distribution<%1%>&)', sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location('boost::math::kurtosis(const lognormal_distribution<%1%>&)', dist.location(), (result, 0))):
        return result[0]
    return _exp(4.0 * ss) + 2.0 * _exp(3.0 * ss) + 3.0 * _exp(2.0 * ss) - 3.0
def kurtosis_excess_lognormal(dist):
    sigma = dist.scale()
    ss = sigma * sigma
    result = [0.0]
    if 0 == int(check_scale('boost::math::kurtosis_excess(const lognormal_distribution<%1%>&)', sigma, (result, 0))):
        return result[0]
    if 0 == int(check_location('boost::math::kurtosis_excess(const lognormal_distribution<%1%>&)', dist.location(), (result, 0))):
        return result[0]
    return _exp(4.0 * ss) + 2.0 * _exp(3.0 * ss) + 3.0 * _exp(2.0 * ss) - 6.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale
from ..distributions.normal import cdf_normal, cdf_normal_complement, normal_distribution, quantile_normal, quantile_normal_complement
from ..special_functions.expm1 import expm1
