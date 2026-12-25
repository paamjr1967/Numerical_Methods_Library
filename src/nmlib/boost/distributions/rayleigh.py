"""rayleigh

Copyright Paul A. Bristow 2007.
Copyright Matt Borland 2023.

Translated from boost/math/distributions/rayleigh.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf, _isnan

def verify_sigma(function, sigma, presult):
    if sigma <= 0.0 or not _isfinite(sigma):
        presult[0][presult[1]] = _raise_domain_error(function, 'The scale parameter "sigma" must be > 0 and finite, but was: %1%.', sigma)
        return False
    return True
def verify_rayleigh_x(function, x, presult):
    if x < 0.0 or _isnan(x):
        presult[0][presult[1]] = _raise_domain_error(function, 'The random variable must be >= 0, but was: %1%.', x)
        return False
    return True
class rayleigh_distribution():
    def __init__(self):
        self.m_sigma = 0.0
    def init(self, l_sigma):
        self.m_sigma = l_sigma
        err = [0.0]
        verify_sigma('boost::math::rayleigh_distribution<%1%>::rayleigh_distribution', l_sigma, (err, 0))
        return self
    def sigma(self):
        return self.m_sigma
def support_rayleigh(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_rayleigh(dist, x):
    sigma = dist.sigma()
    result = [0.0]
    function = 'boost::math::pdf(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    if 0 == int(verify_rayleigh_x(function, x, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    sigmasqr = sigma * sigma
    result[0] = _div(x * _exp(_div(-(x * x), 2.0 * sigmasqr)), sigmasqr)
    return result[0]
def logpdf_rayleigh(dist, x):
    sigma = dist.sigma()
    result = [-_inf]
    function = 'boost::math::logpdf(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    if 0 == int(verify_rayleigh_x(function, x, (result, 0))):
        return result[0]
    if _isinf(x):
        return result[0]
    result[0] = _div(-(x * x), 2.0 * sigma * sigma) - 2.0 * _log(sigma) + _log(x)
    return result[0]
def cdf_rayleigh(dist, x):
    result = [0.0]
    sigma = dist.sigma()
    function = 'boost::math::cdf(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    if 0 == int(verify_rayleigh_x(function, x, (result, 0))):
        return result[0]
    result[0] = -expm1(_div(-x * x, 2.0 * sigma * sigma))
    return result[0]
def logcdf_rayleigh(dist, x):
    result = [0.0]
    sigma = dist.sigma()
    function = 'boost::math::logcdf(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return -_inf
    if 0 == int(verify_rayleigh_x(function, x, (result, 0))):
        return -_inf
    result[0] = log1p(-_exp(_div(-x * x, 2.0 * sigma * sigma)))
    return result[0]
def quantile_rayleigh(dist, p):
    result = [0.0]
    sigma = dist.sigma()
    function = 'boost::math::quantile(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = _sqrt(-2.0 * sigma * sigma * log1p(-p))
    return result[0]
def cdf_rayleigh_complement(c):
    result = [0.0]
    sigma = c.dist.sigma()
    function = 'boost::math::cdf(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    x = c.param
    if 0 == int(verify_rayleigh_x(function, x, (result, 0))):
        return result[0]
    ea = _div(x * x, 2.0 * sigma * sigma)
    if ea >= 1.7976931348623157e+308:
        return 0.0
    result[0] = _exp(-ea)
    return result[0]
def quantile_rayleigh_complement(c):
    result = [0.0]
    sigma = c.dist.sigma()
    function = 'boost::math::quantile(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    q = c.param
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 1.0:
        return 0.0
    if q == 0.0:
        return _raise_overflow_error(function, None)
    result[0] = _sqrt(-2.0 * sigma * sigma * _log(q))
    return result[0]
def mean_rayleigh(dist):
    result = [0.0]
    sigma = dist.sigma()
    function = 'boost::math::mean(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    return sigma * 1.2533141373155003
def variance_rayleigh(dist):
    result = [0.0]
    sigma = dist.sigma()
    function = 'boost::math::variance(const rayleigh_distribution<%1%>&, %1%)'
    if 0 == int(verify_sigma(function, sigma, (result, 0))):
        return result[0]
    return (0.8584073464102068 * sigma * sigma)/2.0
def mode_rayleigh(dist):
    return dist.sigma()
def median_rayleigh(dist):
    return 1.1774100225154747 * dist.sigma()
def skewness_rayleigh(_a):
    return 0.6311106578189372
def kurtosis_rayleigh(_a):
    return 3.245089300687638
def kurtosis_excess_rayleigh(_a):
    return 0.24508930068763807

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability
from ..special_functions.expm1 import expm1
from ..special_functions.log1p import log1p
