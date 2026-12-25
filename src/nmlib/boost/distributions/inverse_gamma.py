"""inverse_gamma

Copyright Paul A. Bristow 2010.
Copyright John Maddock 2010.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/inverse_gamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_inverse_gamma_shape(function, shape, result):
    if shape < 0.0 or not _isfinite(shape):
        result[0][result[1]] = _raise_domain_error(function, 'Shape parameter is %1%, but must be >= 0 !', shape)
        return False
    return True
def check_inverse_gamma_x(function, x, result):
    if x < 0.0 or not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'Random variate is %1% but must be >= 0 !', x)
        return False
    return True
def check_inverse_gamma(function, scale, shape, result):
    return check_scale(function, scale, result) and check_inverse_gamma_shape(function, shape, result)
class inverse_gamma_distribution():
    def __init__(self):
        self.m_shape = 0.0
        self.m_scale = 0.0
    def init(self, l_shape, l_scale):
        self.m_shape = l_shape
        self.m_scale = l_scale
        result = [0.0]
        check_inverse_gamma('boost::math::inverse_gamma_distribution<%1%>::inverse_gamma_distribution', l_scale, l_shape, (result, 0))
        return self
    def shape(self):
        return self.m_shape
    def scale(self):
        return self.m_scale
def support_inverse_gamma(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_inverse_gamma(dist, x):
    function = 'boost::math::pdf(const inverse_gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    elif 0 == int(check_inverse_gamma_x(function, x, (result, 0))):
        return result[0]
    result[0] = _div(scale, x)
    if result[0] < 2.2250738585072014e-308:
        return 0.0
    result[0] = gamma_p_derivative(shape, result[0]) * scale
    if 0.0 != result[0]:
        if x < 0.0:
            lim = 1.7976931348623157e+308 * x
            if lim < result[0]:
                return _raise_overflow_error(function, 'PDF is infinite.')
            result[0] = _div(result[0], x)
            if lim < result[0]:
                return _raise_overflow_error(function, 'PDF is infinite.')
            result[0] = _div(result[0], x)
        result[0] = _div(result[0], x * x)
    return result[0]
def logpdf_inverse_gamma(dist, x):
    function = 'boost::math::logpdf(const inverse_gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [-_inf]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if x == 0.0:
        return result[0]
    elif 0 == int(check_inverse_gamma_x(function, x, (result, 0))):
        return result[0]
    result[0] = _div(scale, x)
    if result[0] < 2.2250738585072014e-308:
        return result[0]
    if not _isfinite(x * x):
        return _raise_overflow_error(function, 'PDF is infinite.')
    return shape * _log(scale) + (-shape - 1.0) * _log(x) - lgamma_6(shape) - _div(scale, x)
def cdf_inverse_gamma(dist, x):
    function = 'boost::math::cdf(const inverse_gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if x == 0.0:
        return 0.0
    elif 0 == int(check_inverse_gamma_x(function, x, (result, 0))):
        return result[0]
    result[0] = gamma_q(shape, _div(scale, x))
    return result[0]
def quantile_inverse_gamma(dist, p):
    function = 'boost::math::quantile(const inverse_gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = gamma_q_inv(shape, p)
    if result[0] < 1.0 and result[0] * 1.7976931348623157e+308 < scale:
        return _raise_overflow_error(function, 'Value of random variable in inverse gamma distribution quantile is infinite.')
    result[0] = _div(scale, result[0])
    return result[0]
def cdf_inverse_gamma_complement(c):
    function = 'boost::math::quantile(const gamma_distribution<%1%>&, %1%)'
    shape = c.dist.shape()
    scale = c.dist.scale()
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_inverse_gamma_x(function, c.param, (result, 0))):
        return result[0]
    if c.param == 0.0:
        return 1.0
    result[0] = gamma_p(shape, _div(scale, c.param))
    return result[0]
def logcdf_inverse_gamma(dist, x):
    function = 'boost::math::logcdf(const inverse_gamma_distribution<%1%>&, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if x == 0.0:
        return _log(0.0)
    if 0 == int(check_inverse_gamma_x(function, x, (result, 0))):
        return result[0]
    return lgamma_q(shape, _div(scale, x))
def quantile_inverse_gamma_complement(c):
    function = 'boost::math::quantile(const inverse_gamma_distribution<%1%>&, %1%)'
    shape = c.dist.shape()
    scale = c.dist.scale()
    q = c.param
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 0.0:
        return _raise_overflow_error(function, None)
    result[0] = gamma_p_inv(shape, q)
    if result[0] < 1.0 and result[0] * 1.7976931348623157e+308 < scale:
        return _raise_overflow_error(function, 'Value of random variable in inverse gamma distribution quantile is infinite.')
    result[0] = _div(scale, result[0])
    return result[0]
def mean_inverse_gamma(dist):
    function = 'boost::math::mean(const inverse_gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if shape <= 1.0 or not _isfinite(shape):
        result[0] = _raise_domain_error(function, 'Shape parameter is %1%, but for a defined mean it must be > 1', shape)
        return result[0]
    result[0] = _div(scale, shape - 1.0)
    return result[0]
def variance_inverse_gamma(dist):
    function = 'boost::math::variance(const inverse_gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if shape <= 2.0 or not _isfinite(shape):
        result[0] = _raise_domain_error(function, 'Shape parameter is %1%, but for a defined variance it must be > 2', shape)
        return result[0]
    result[0] = _div(scale * scale, (shape - 1.0) * (shape - 1.0) * (shape - 2.0))
    return result[0]
def mode_inverse_gamma(dist):
    function = 'boost::math::mode(const inverse_gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_inverse_gamma(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = _div(scale, shape + 1.0)
    return result[0]
def skewness_inverse_gamma(dist):
    function = 'boost::math::skewness(const inverse_gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if shape <= 3.0 or not _isfinite(shape):
        result[0] = _raise_domain_error(function, 'Shape parameter is %1%, but for a defined skewness it must be > 3', shape)
        return result[0]
    result[0] = _div(4.0 * _sqrt(shape - 2.0), shape - 3.0)
    return result[0]
def kurtosis_excess_inverse_gamma(dist):
    function = 'boost::math::kurtosis_excess(const inverse_gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if shape <= 4.0 or not _isfinite(shape):
        result[0] = _raise_domain_error(function, 'Shape parameter is %1%, but for a defined kurtosis excess it must be > 4', shape)
        return result[0]
    result[0] = _div(30.0 * shape - 66.0, (shape - 3.0) * (shape - 4.0))
    return result[0]
def kurtosis_inverse_gamma(dist):
    function = 'boost::math::kurtosis(const inverse_gamma_distribution<%1%>&)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if shape <= 4.0 or not _isfinite(shape):
        result[0] = _raise_domain_error(function, 'Shape parameter is %1%, but for a defined kurtosis it must be > 4', shape)
        return result[0]
    return kurtosis_excess_inverse_gamma(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability, check_scale
from ..special_functions.detail.igamma_inverse import gamma_p_inv, gamma_q_inv
from ..special_functions.gamma import gamma_p, gamma_p_derivative, gamma_q, lgamma_6, lgamma_q
