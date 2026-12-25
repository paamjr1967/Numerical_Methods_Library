"""pareto

Copyright John Maddock 2007.
Copyright Paul A. Bristow 2007, 2009
Copyright Matt Borland 2023.

Translated from boost/math/distributions/pareto.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_pareto_scale(function, scale, result):
    if _isfinite(scale):
        if scale > 0.0:
            return True
        result[0][result[1]] = _raise_domain_error(function, 'Scale parameter is %1%, but must be > 0!', scale)
        return False
    result[0][result[1]] = _raise_domain_error(function, 'Scale parameter is %1%, but must be finite!', scale)
    return False
def check_pareto_shape(function, shape, result):
    if _isfinite(shape):
        if shape > 0.0:
            return True
        result[0][result[1]] = _raise_domain_error(function, 'Shape parameter is %1%, but must be > 0!', shape)
        return False
    result[0][result[1]] = _raise_domain_error(function, 'Shape parameter is %1%, but must be finite!', shape)
    return False
def check_pareto_x(function, x, result):
    if _isfinite(x):
        if x > 0.0:
            return True
        result[0][result[1]] = _raise_domain_error(function, 'x parameter is %1%, but must be > 0 !', x)
        return False
    result[0][result[1]] = _raise_domain_error(function, 'x parameter is %1%, but must be finite!', x)
    return False
def check_pareto(function, scale, shape, result):
    return check_pareto_scale(function, scale, result) and check_pareto_shape(function, shape, result)
class pareto_distribution():
    def __init__(self):
        self.m_scale = 0.0
        self.m_shape = 0.0
    def init(self, l_scale, l_shape):
        self.m_scale = l_scale
        self.m_shape = l_shape
        result = [0.0]
        check_pareto('boost::math::pareto_distribution<%1%>::pareto_distribution', l_scale, l_shape, (result, 0))
        return self
    def scale(self):
        return self.m_scale
    def shape(self):
        return self.m_shape
def support_pareto(dist):
    return [dist.scale(), 1.7976931348623157e+308]
def pdf_pareto(dist, x):
    function = 'boost::math::pdf(const pareto_distribution<%1%>&, %1%)'
    scale = dist.scale()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_pareto_x(function, x, (result, 0)) and check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if x < scale:
        return 0.0
    result[0] = _div(shape * _pow(scale, shape), _pow(x, shape + 1.0))
    return result[0]
def cdf_pareto(dist, x):
    function = 'boost::math::cdf(const pareto_distribution<%1%>&, %1%)'
    scale = dist.scale()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_pareto_x(function, x, (result, 0)) and check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if x <= scale:
        return 0.0
    result[0] = -powm1_2(_div(scale, x), shape)
    return result[0]
def logcdf_pareto(dist, x):
    function = 'boost::math::logcdf(const pareto_distribution<%1%>&, %1%)'
    scale = dist.scale()
    shape = dist.shape()
    result = [0.0]
    if 0 == int(check_pareto_x(function, x, (result, 0)) and check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if x <= scale:
        return -_inf
    result[0] = log1p(-_pow(_div(scale, x), shape))
    return result[0]
def quantile_pareto(dist, p):
    function = 'boost::math::quantile(const pareto_distribution<%1%>&, %1%)'
    result = [0.0]
    scale = dist.scale()
    shape = dist.shape()
    if 0 == int(check_probability(function, p, (result, 0)) and check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if p == 0.0:
        return scale
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = _div(scale, _pow(1.0 - p, _div(1.0, shape)))
    return result[0]
def cdf_pareto_complement(c):
    function = 'boost::math::cdf(const pareto_distribution<%1%>&, %1%)'
    result = [0.0]
    x = c.param
    scale = c.dist.scale()
    shape = c.dist.shape()
    if 0 == int(check_pareto_x(function, x, (result, 0)) and check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if x <= scale:
        return 1.0
    result[0] = _pow(_div(scale, x), shape)
    return result[0]
def quantile_pareto_complement(c):
    function = 'boost::math::quantile(const pareto_distribution<%1%>&, %1%)'
    result = [0.0]
    q = c.param
    scale = c.dist.scale()
    shape = c.dist.shape()
    if 0 == int(check_probability(function, q, (result, 0)) and check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if q == 1.0:
        return scale
    if q == 0.0:
        return _raise_overflow_error(function, None)
    result[0] = _div(scale, _pow(q, _div(1.0, shape)))
    return result[0]
def mean_pareto(dist):
    result = [0.0]
    function = 'boost::math::mean(const pareto_distribution<%1%>&, %1%)'
    if 0 == int(check_pareto(function, dist.scale(), dist.shape(), (result, 0))):
        return result[0]
    if dist.shape() > 1.0:
        return _div(dist.shape() * dist.scale(), dist.shape() - 1.0)
    return 1.7976931348623157e+308
def mode_pareto(dist):
    return dist.scale()
def median_pareto(dist):
    result = [0.0]
    function = 'boost::math::median(const pareto_distribution<%1%>&, %1%)'
    if 0 == int(check_pareto(function, dist.scale(), dist.shape(), (result, 0))):
        return result[0]
    return dist.scale() * _pow(2.0, _div(1.0, dist.shape()))
def variance_pareto(dist):
    result = [0.0]
    scale = dist.scale()
    shape = dist.shape()
    function = 'boost::math::variance(const pareto_distribution<%1%>&, %1%)'
    if 0 == int(check_pareto(function, scale, shape, (result, 0))):
        return result[0]
    if shape > 2.0:
        result[0] = _div(scale * scale * shape, (shape - 1.0) * (shape - 1.0) * (shape - 2.0))
    else:
        result[0] = _raise_domain_error(function, 'variance is undefined for shape <= 2, but got %1%.', dist.shape())
    return result[0]
def skewness_pareto(dist):
    result = [0.0]
    shape = dist.shape()
    function = 'boost::math::pdf(const pareto_distribution<%1%>&, %1%)'
    if 0 == int(check_pareto(function, dist.scale(), shape, (result, 0))):
        return result[0]
    if shape > 3.0:
        result[0] = _div(_sqrt(_div(shape - 2.0, shape)) * 2.0 * (shape + 1.0), shape - 3.0)
    else:
        result[0] = _raise_domain_error(function, 'skewness is undefined for shape <= 3, but got %1%.', dist.shape())
    return result[0]
def kurtosis_pareto(dist):
    result = [0.0]
    shape = dist.shape()
    function = 'boost::math::pdf(const pareto_distribution<%1%>&, %1%)'
    if 0 == int(check_pareto(function, dist.scale(), shape, (result, 0))):
        return result[0]
    if shape > 4.0:
        result[0] = _div(3.0 * ((shape - 2.0) * (3.0 * shape * shape + shape + 2.0)), shape * (shape - 3.0) * (shape - 4.0))
    else:
        result[0] = _raise_domain_error(function, 'kurtosis_excess is undefined for shape <= 4, but got %1%.', shape)
    return result[0]
def kurtosis_excess_pareto(dist):
    result = [0.0]
    shape = dist.shape()
    function = 'boost::math::pdf(const pareto_distribution<%1%>&, %1%)'
    if 0 == int(check_pareto(function, dist.scale(), shape, (result, 0))):
        return result[0]
    if shape > 4.0:
        result[0] = _div(6.0 * (shape * shape * shape + shape * shape - 6.0 * shape - 2.0), shape * (shape - 3.0) * (shape - 4.0))
    else:
        result[0] = _raise_domain_error(function, 'kurtosis_excess is undefined for shape <= 4, but got %1%.', dist.shape())
    return result[0]

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability
from ..special_functions.log1p import log1p
from ..special_functions.powm1 import powm1_2
