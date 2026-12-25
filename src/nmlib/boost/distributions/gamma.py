"""gamma

Copyright John Maddock 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/gamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_gamma_shape(function, shape, result):
    if shape <= 0.0 or not _isfinite(shape):
        result[0][result[1]] = _raise_domain_error(function, 'Shape parameter is %1%, but must be > 0 !', shape)
        return False
    return True
def check_gamma_x(function, x, result):
    if x < 0.0 or not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'Random variate is %1% but must be >= 0 !', x)
        return False
    return True
def check_gamma(function, scale, shape, result):
    return check_scale(function, scale, result) and check_gamma_shape(function, shape, result)
class gamma_distribution():
    def __init__(self):
        self.m_shape = 0.0
        self.m_scale = 0.0
    def init(self, l_shape, l_scale):
        self.m_shape = l_shape
        self.m_scale = l_scale
        result = [0.0]
        check_gamma('boost::math::gamma_distribution<%1%>::gamma_distribution', l_scale, l_shape, (result, 0))
        return self
    def shape(self):
        return self.m_shape
    def scale(self):
        return self.m_scale
def support_gamma(_a):
    return [2.2250738585072014e-308, 1.7976931348623157e+308]
def pdf_gamma(dist, x):
    function = 'boost::math::pdf(const gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_gamma_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    result[0] = _div(gamma_p_derivative(shape, _div(x, scale)), scale)
    return result[0]
def logpdf_gamma(dist, x):
    function = 'boost::math::logpdf(const gamma_distribution<%1%>&, %1%)'
    k = dist.shape()
    theta = dist.scale()
    result = [-_inf]
    if 0 == int(check_gamma(function, theta, k, (result, 0))):
        return result[0]
    if 0 == int(check_gamma_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        return _nan
    result[0] = -k * _log(theta) + (k - 1.0) * _log(x) - lgamma_6(k) - _div(x, theta)
    return result[0]
def cdf_gamma(dist, x):
    function = 'boost::math::cdf(const gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_gamma_x(function, x, (result, 0))):
        return result[0]
    result[0] = gamma_p(shape, _div(x, scale))
    return result[0]
def quantile_gamma(dist, p):
    function = 'boost::math::quantile(const gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = gamma_p_inv(shape, p) * scale
    return result[0]
def cdf_gamma_complement(c):
    function = 'boost::math::quantile(const gamma_distribution<%1%>&, %1%)'
    shape = c.dist.shape()
    scale = c.dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_gamma_x(function, c.param, (result, 0))):
        return result[0]
    result[0] = gamma_q(shape, _div(c.param, scale))
    return result[0]
def logcdf_gamma(dist, x):
    function = 'boost::math::logcdf(const gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_gamma_x(function, x, (result, 0))):
        return result[0]
    return lgamma_p(shape, _div(x, scale))
def quantile_gamma_complement(c):
    function = 'boost::math::quantile(const gamma_distribution<%1%>&, %1%)'
    shape = c.dist.shape()
    scale = c.dist.scale()
    q = c.param
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 0.0:
        return _raise_overflow_error(function, None)
    result[0] = gamma_q_inv(shape, q) * scale
    return result[0]
def mean_gamma(dist):
    function = 'boost::math::mean(const gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = shape * scale
    return result[0]
def variance_gamma(dist):
    function = 'boost::math::variance(const gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = shape * scale * scale
    return result[0]
def mode_gamma(dist):
    function = 'boost::math::mode(const gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if shape < 1.0:
        return _raise_domain_error(function, 'The mode of the gamma distribution is only defined for values of the shape parameter >= 1, but got %1%.', shape)
    result[0] = (shape - 1.0) * scale
    return result[0]
def skewness_gamma(dist):
    function = 'boost::math::skewness(const gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = _div(2.0, _sqrt(shape))
    return result[0]
def kurtosis_excess_gamma(dist):
    function = 'boost::math::kurtosis_excess(const gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_gamma(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = _div(6.0, shape)
    return result[0]
def kurtosis_gamma(dist):
    return kurtosis_excess_gamma(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability, check_scale
from ..special_functions.detail.igamma_inverse import gamma_p_inv, gamma_q_inv
from ..special_functions.gamma import gamma_p, gamma_p_derivative, gamma_q, lgamma_6, lgamma_p
