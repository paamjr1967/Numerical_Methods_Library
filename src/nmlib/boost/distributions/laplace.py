"""laplace

Copyright Thijs van den Berg, 2008.
Copyright John Maddock 2008.
Copyright Paul A. Bristow 2008, 2014.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/laplace.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

class laplace_distribution():
    def __init__(self):
        self.m_location = 0.0
        self.m_scale = 0.0
    def init(self, l_location, l_scale):
        self.m_location = l_location
        self.m_scale = l_scale
        result = [0.0]
        self.check_parameters('boost::math::laplace_distribution<%1%>::laplace_distribution()', (result, 0))
        return self
    def location(self):
        return self.m_location
    def scale(self):
        return self.m_scale
    def check_parameters(self, function, result):
        if 0 == int(check_scale(function, self.m_scale, result)):
            return False
        if 0 == int(check_location(function, self.m_location, result)):
            return False
        return True
def support_laplace(_a):
    return [-_inf, _inf]
def pdf_laplace(dist, x):
    result = [0.0]
    function = 'boost::math::pdf(const laplace_distribution<%1%>&, %1%))'
    if 0 == int(dist.check_parameters(function, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    scale = dist.scale()
    location = dist.location()
    exponent = x - location
    if exponent > 0.0:
        exponent = -exponent
    exponent = _div(exponent, scale)
    result[0] = _exp(exponent)
    result[0] = _div(result[0], 2.0 * scale)
    return result[0]
def logpdf_laplace(dist, x):
    result = [-_inf]
    function = 'boost::math::logpdf(const laplace_distribution<%1%>&, %1%))'
    if 0 == int(dist.check_parameters(function, (result, 0))):
        return result[0]
    if _isinf(x):
        return result[0]
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    mu = dist.location()
    b = dist.scale()
    if abs(b) < 2.220446049250313e-16:
        result[0] = _log(pdf_laplace(dist, x))
    else:
        log2 = 0.6931471805599453
        result[0] = _div(-abs(x - mu), b) - _log(b) - 0.6931471805599453
    return result[0]
def cdf_laplace(dist, x):
    result = [0.0]
    function = 'boost::math::cdf(const laplace_distribution<%1%>&, %1%)'
    if 0 == int(dist.check_parameters(function, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 0.0
        return 1.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    scale = dist.scale()
    location = dist.location()
    if x < location:
        result[0] = _exp(_div(x - location, scale))/2.0
    else:
        result[0] = 1.0 - _exp(_div(location - x, scale))/2.0
    return result[0]
def logcdf_laplace(dist, x):
    result = [0.0]
    function = 'boost::math::logcdf(const laplace_distribution<%1%>&, %1%)'
    if 0 == int(dist.check_parameters(function, (result, 0))):
        return result[0]
    if _isinf(x):
        return -_raise_overflow_error(function, None) if x < 0.0 else 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    scale = dist.scale()
    location = dist.location()
    if x < location:
        result[0] = _div(x - location, scale) - 0.6931471805599453
    else:
        result[0] = log1p_2((-_exp(_div(location - x, scale)))/2.0)
    return result[0]
def quantile_laplace(dist, p):
    result = [0.0]
    function = 'boost::math::quantile(const laplace_distribution<%1%>&, %1%)'
    if 0 == int(dist.check_parameters(function, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        result[0] = _raise_overflow_error(function, 'probability parameter is 0, but must be > 0!')
        return -result[0]
    if p == 1.0:
        result[0] = _raise_overflow_error(function, 'probability parameter is 1, but must be < 1!')
        return result[0]
    scale = dist.scale()
    location = dist.location()
    if p - 0.5 < 0.0:
        result[0] = location + scale * _log(p * 2.0)
    else:
        result[0] = location - scale * _log(-p * 2.0 + 2.0)
    return result[0]
def cdf_laplace_complement(c):
    scale = c.dist.scale()
    location = c.dist.location()
    x = c.param
    result = [0.0]
    function = 'boost::math::cdf(const complemented2_type<laplace_distribution<%1%>, %1%>&)'
    if 0 == int(c.dist.check_parameters(function, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 1.0
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    if -x < -location:
        result[0] = _exp(_div(-x + location, scale))/2.0
    else:
        result[0] = 1.0 - _exp(_div(-location + x, scale))/2.0
    return result[0]
def quantile_laplace_complement(c):
    scale = c.dist.scale()
    location = c.dist.location()
    q = c.param
    result = [0.0]
    function = 'quantile(const complemented2_type<laplace_distribution<%1%>, %1%>&)'
    if 0 == int(c.dist.check_parameters(function, (result, 0))):
        return result[0]
    if q == 0.0:
        return _inf
    if q == 1.0:
        return -_inf
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if 0.5 - q < 0.0:
        result[0] = location + scale * _log(-q * 2.0 + 2.0)
    else:
        result[0] = location - scale * _log(q * 2.0)
    return result[0]
def mean_laplace(dist):
    return dist.location()
def standard_deviation_laplace(dist):
    return 1.4142135623730951 * dist.scale()
def mode_laplace(dist):
    return dist.location()
def median_laplace(dist):
    return dist.location()
def skewness_laplace(_a):
    return 0.0
def kurtosis_laplace(_a):
    return 6.0
def kurtosis_excess_laplace(_a):
    return 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
from ..special_functions.log1p import log1p_2
