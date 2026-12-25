"""weibull

Copyright John Maddock 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/weibull.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_weibull_shape(function, shape, result):
    if shape <= 0.0 or not _isfinite(shape):
        result[0][result[1]] = _raise_domain_error(function, 'Shape parameter is %1%, but must be > 0 !', shape)
        return False
    return True
def check_weibull_x(function, x, result):
    if x < 0.0 or not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'Random variate is %1% but must be >= 0 !', x)
        return False
    return True
def check_weibull(function, scale, shape, result):
    return check_scale(function, scale, result) and check_weibull_shape(function, shape, result)
class weibull_distribution():
    def __init__(self):
        self.m_shape = 0.0
        self.m_scale = 0.0
    def init(self, l_shape, l_scale):
        self.m_shape = l_shape
        self.m_scale = l_scale
        result = [0.0]
        check_weibull('boost::math::weibull_distribution<%1%>::weibull_distribution', l_scale, l_shape, (result, 0))
        return self
    def shape(self):
        return self.m_shape
    def scale(self):
        return self.m_scale
def support_weibull(_a):
    return [2.2250738585072014e-308, 1.7976931348623157e+308]
def pdf_weibull(dist, x):
    function = 'boost::math::pdf(const weibull_distribution<%1%>, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_weibull_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        if shape == 1.0:
            return _div(1.0, scale)
        if shape > 1.0:
            return 0.0
        return _raise_overflow_error(function, None)
    result[0] = _exp(-_pow(_div(x, scale), shape))
    result[0] *= _div(_pow(_div(x, scale), shape - 1.0) * shape, scale)
    return result[0]
def logpdf_weibull(dist, x):
    function = 'boost::math::logpdf(const weibull_distribution<%1%>, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_weibull_x(function, x, (result, 0))):
        return result[0]
    if x == 0.0:
        if shape == 1.0:
            return _log(_div(1.0, scale))
        if shape > 1.0:
            return -_raise_overflow_error(function, None)
        return _raise_overflow_error(function, None)
    result[0] = _log(shape) - shape * _log(scale) + _log(x) * (shape - 1.0) - _pow(_div(x, scale), shape)
    return result[0]
def cdf_weibull(dist, x):
    function = 'boost::math::cdf(const weibull_distribution<%1%>, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_weibull_x(function, x, (result, 0))):
        return result[0]
    result[0] = -expm1(-_pow(_div(x, scale), shape))
    return result[0]
def logcdf_weibull(dist, x):
    function = 'boost::math::logcdf(const weibull_distribution<%1%>, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_weibull_x(function, x, (result, 0))):
        return result[0]
    result[0] = log1p(-_exp(-_pow(_div(x, scale), shape)))
    return result[0]
def quantile_weibull(dist, p):
    function = 'boost::math::quantile(const weibull_distribution<%1%>, %1%)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = scale * _pow(-log1p(-p), _div(1.0, shape))
    return result[0]
def cdf_weibull_complement(c):
    function = 'boost::math::cdf(const weibull_distribution<%1%>, %1%)'
    shape = c.dist.shape()
    scale = c.dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_weibull_x(function, c.param, (result, 0))):
        return result[0]
    result[0] = _exp(-_pow(_div(c.param, scale), shape))
    return result[0]
def quantile_weibull_complement(c):
    function = 'boost::math::quantile(const weibull_distribution<%1%>, %1%)'
    shape = c.dist.shape()
    scale = c.dist.scale()
    q = c.param
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 0.0:
        return _raise_overflow_error(function, None)
    result[0] = scale * _pow(-_log(q), _div(1.0, shape))
    return result[0]
def mean_weibull(dist):
    function = 'boost::math::mean(const weibull_distribution<%1%>)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = scale * tgamma_5(1.0 + _div(1.0, shape))
    return result[0]
def variance_weibull(dist):
    shape = dist.shape()
    scale = dist.scale()
    function = 'boost::math::variance(const weibull_distribution<%1%>)'
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = tgamma_5(1.0 + _div(1.0, shape))
    result[0] *= -result[0]
    result[0] += tgamma_5(1.0 + _div(2.0, shape))
    result[0] *= scale * scale
    return result[0]
def mode_weibull(dist):
    function = 'boost::math::mode(const weibull_distribution<%1%>)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    if shape <= 1.0:
        return 0.0
    result[0] = scale * _pow(_div(shape - 1.0, shape), _div(1.0, shape))
    return result[0]
def median_weibull(dist):
    function = 'boost::math::median(const weibull_distribution<%1%>)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    result[0] = scale * _pow(0.6931471805599453, _div(1.0, shape))
    return result[0]
def skewness_weibull(dist):
    function = 'boost::math::skewness(const weibull_distribution<%1%>)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    g1 = tgamma_5(1.0 + _div(1.0, shape))
    g2 = tgamma_5(1.0 + _div(2.0, shape))
    g3 = tgamma_5(1.0 + _div(3.0, shape))
    d = _pow(g2 - g1 * g1, 1.5)
    result[0] = _div(2.0 * g1 * g1 * g1 - 3.0 * g1 * g2 + g3, d)
    return result[0]
def kurtosis_excess_weibull(dist):
    function = 'boost::math::kurtosis_excess(const weibull_distribution<%1%>)'
    shape = dist.shape()
    scale = dist.scale()
    result = [0.0]
    if 0 == int(check_weibull(function, scale, shape, (result, 0))):
        return result[0]
    g1 = tgamma_5(1.0 + _div(1.0, shape))
    g2 = tgamma_5(1.0 + _div(2.0, shape))
    g3 = tgamma_5(1.0 + _div(3.0, shape))
    g4 = tgamma_5(1.0 + _div(4.0, shape))
    g1_2 = g1 * g1
    g1_4 = g1_2 * g1_2
    d = g2 - g1_2
    d *= d
    result[0] = -6.0 * g1_4 + 12.0 * g1_2 * g2 - 3.0 * g2 * g2 - 4.0 * g1 * g3 + g4
    result[0] = _div(result[0], d)
    return result[0]
def kurtosis_weibull(dist):
    return kurtosis_excess_weibull(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability, check_scale
from ..special_functions.expm1 import expm1
from ..special_functions.gamma import tgamma_5
from ..special_functions.log1p import log1p
