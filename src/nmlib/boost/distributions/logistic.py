"""logistic

Copyright 2008 Gautam Sewani
Copyright 2024 Matt Borland

Translated from boost/math/distributions/logistic.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

class logistic_distribution():
    def __init__(self):
        self.m_location = 0.0
        self.m_scale = 0.0
    def init(self, l_location, l_scale):
        self.m_location = l_location
        self.m_scale = l_scale
        function = 'boost::math::logistic_distribution<%1%>::logistic_distribution'
        result = [0.0]
        check_scale(function, l_scale, (result, 0))
        check_location(function, l_location, (result, 0))
        return self
    def scale(self):
        return self.m_scale
    def location(self):
        return self.m_location
def support_logistic(_a):
    return [-1.7976931348623157e+308, 1.7976931348623157e+308]
def pdf_logistic(dist, x):
    function = 'boost::math::pdf(const logistic_distribution<%1%>&, %1%)'
    scale = dist.scale()
    location = dist.location()
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    exp_term = _div(location - x, scale)
    if abs(exp_term) > log_max_value():
        return 0.0
    exp_term = _exp(exp_term)
    if exp_term * scale > 1.0 and exp_term > _div(1.7976931348623157e+308, scale * exp_term):
        return _div(1.0, scale * exp_term)
    return _div(exp_term, scale * (1.0 + exp_term) * (1.0 + exp_term))
def cdf_logistic(dist, x):
    scale = dist.scale()
    location = dist.location()
    result = [0.0]
    function = 'boost::math::cdf(const logistic_distribution<%1%>&, %1%)'
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 0.0
        return 1.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    power = _div(x - location, scale)
    return logistic_sigmoid(power)
def logcdf_logistic(dist, x):
    scale = dist.scale()
    location = dist.location()
    result = [0.0]
    function = 'boost::math::logcdf(const logistic_distribution<%1%>&, %1%)'
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if _isinf(x):
        return -_raise_overflow_error(function, None) if x < 0.0 else 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    power = _div(location - x, scale)
    if power > log_max_value():
        return 0.0
    if power < -log_max_value():
        return 1.0
    return -log1p_2(_exp(power))
def quantile_logistic(dist, p):
    location = dist.location()
    scale = dist.scale()
    function = 'boost::math::quantile(const logistic_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return -_raise_overflow_error(function, 'probability argument is 0, must be >0 and <1')
    if p == 1.0:
        return _raise_overflow_error(function, 'probability argument is 1, must be >0 and <1')
    return location + scale * logit(p)
def cdf_logistic_complement(c):
    location = c.dist.location()
    scale = c.dist.scale()
    x = c.param
    function = 'boost::math::cdf(const complement(logistic_distribution<%1%>&), %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 1.0
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    power = _div(location - x, scale)
    return logistic_sigmoid(power)
def quantile_logistic_complement(c):
    scale = c.dist.scale()
    location = c.dist.location()
    function = 'boost::math::quantile(const complement(logistic_distribution<%1%>&), %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, scale, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, location, (result, 0))):
        return result[0]
    q = c.param
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 1.0:
        return -_raise_overflow_error(function, 'probability argument is 1, but must be >0 and <1')
    if q == 0.0:
        return _raise_overflow_error(function, 'probability argument is 0, but must be >0 and <1')
    return location - scale * logit(q)
def mean_logistic(dist):
    return dist.location()
def variance_logistic(dist):
    scale = dist.scale()
    return (9.869604401089358 * scale * scale)/3.0
def mode_logistic(dist):
    return dist.location()
def median_logistic(dist):
    return dist.location()
def skewness_logistic(_a):
    return 0.0
def kurtosis_excess_logistic(_a):
    return 1.2
def kurtosis_logistic(dist):
    return kurtosis_excess_logistic(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
from ..special_functions.log1p import log1p_2
from ..special_functions.logistic_sigmoid import logistic_sigmoid
from ..special_functions.logit import logit
from ..tools.precision import log_max_value
