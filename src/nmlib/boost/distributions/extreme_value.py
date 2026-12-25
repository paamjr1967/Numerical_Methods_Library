"""extreme_value

Copyright John Maddock 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/extreme_value.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite, _isinf

def verify_scale_b(function, b, presult):
    if b <= 0.0 or not _isfinite(b):
        presult[0][presult[1]] = _raise_domain_error(function, 'The scale parameter "b" must be finite and > 0, but was: %1%.', b)
        return False
    return True
class extreme_value_distribution():
    def __init__(self):
        self.m_a = 0.0
        self.m_b = 0.0
    def init(self, a, b):
        self.m_a = a
        self.m_b = b
        err = [0.0]
        verify_scale_b('boost::math::extreme_value_distribution<%1%>::extreme_value_distribution', b, (err, 0))
        check_finite('boost::math::extreme_value_distribution<%1%>::extreme_value_distribution', a, (err, 0))
        return self
    def location(self):
        return self.m_a
    def scale(self):
        return self.m_b
def support_extreme_value(_a):
    return [-1.7976931348623157e+308, 1.7976931348623157e+308]
def pdf_extreme_value(dist, x):
    function = 'boost::math::pdf(const extreme_value_distribution<%1%>&, %1%)'
    a = dist.location()
    b = dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    e = _div(a - x, b)
    if e < log_max_value():
        result[0] = _div(_exp(e) * _exp(-_exp(e)), b)
    return result[0]
def logpdf_extreme_value(dist, x):
    function = 'boost::math::logpdf(const extreme_value_distribution<%1%>&, %1%)'
    a = dist.location()
    b = dist.scale()
    result = [-_inf]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    e = _div(a - x, b)
    if e < log_max_value():
        result[0] = _log(_div(1.0, b)) + e - _exp(e)
    return result[0]
def cdf_extreme_value(dist, x):
    function = 'boost::math::cdf(const extreme_value_distribution<%1%>&, %1%)'
    if _isinf(x):
        return 0.0 if x < 0.0 else 1.0
    a = dist.location()
    b = dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if 0 == int(check_x_3('boost::math::cdf(const extreme_value_distribution<%1%>&, %1%)', x, (result, 0))):
        return result[0]
    result[0] = _exp(-_exp(_div(a - x, b)))
    return result[0]
def logcdf_extreme_value(dist, x):
    function = 'boost::math::logcdf(const extreme_value_distribution<%1%>&, %1%)'
    a = dist.location()
    b = dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if _isinf(x):
        return -_raise_overflow_error(function, None) if x < 0.0 else 0.0
    if 0 == int(check_x_3('boost::math::logcdf(const extreme_value_distribution<%1%>&, %1%)', x, (result, 0))):
        return result[0]
    result[0] = -_exp(_div(a - x, b))
    return result[0]
def quantile_extreme_value(dist, p):
    function = 'boost::math::quantile(const extreme_value_distribution<%1%>&, %1%)'
    a = dist.location()
    b = dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return -_raise_overflow_error(function, None)
    if p == 1.0:
        return _raise_overflow_error(function, None)
    result[0] = a - _log(-_log(p)) * b
    return result[0]
def cdf_extreme_value_complement(c):
    function = 'boost::math::cdf(const extreme_value_distribution<%1%>&, %1%)'
    if _isinf(c.param):
        return 1.0 if c.param < 0.0 else 0.0
    a = c.dist.location()
    b = c.dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if 0 == int(check_x_3(function, c.param, (result, 0))):
        return result[0]
    result[0] = -expm1(-_exp(_div(a - c.param, b)))
    return result[0]
def quantile_extreme_value_complement(c):
    function = 'boost::math::quantile(const extreme_value_distribution<%1%>&, %1%)'
    a = c.dist.location()
    b = c.dist.scale()
    q = c.param
    result = [0.0]
    if 0 == int(verify_scale_b(function, b, (result, 0))):
        return result[0]
    if 0 == int(check_finite(function, a, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 0.0:
        return _raise_overflow_error(function, None)
    if q == 1.0:
        return -_raise_overflow_error(function, None)
    result[0] = a - _log(-log1p(-q)) * b
    return result[0]
def mean_extreme_value(dist):
    a = dist.location()
    b = dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b('boost::math::mean(const extreme_value_distribution<%1%>&)', b, (result, 0))):
        return result[0]
    if 0 == int(check_finite('boost::math::mean(const extreme_value_distribution<%1%>&)', a, (result, 0))):
        return result[0]
    return a + 0.5772156649015329 * b
def standard_deviation_extreme_value(dist):
    b = dist.scale()
    result = [0.0]
    if 0 == int(verify_scale_b('boost::math::standard_deviation(const extreme_value_distribution<%1%>&)', b, (result, 0))):
        return result[0]
    if 0 == int(check_finite('boost::math::standard_deviation(const extreme_value_distribution<%1%>&)', dist.location(), (result, 0))):
        return result[0]
    return _div(3.141592653589793 * b, _sqrt(6.0))
def mode_extreme_value(dist):
    return dist.location()
def median_extreme_value(dist):
    return dist.location() - dist.scale() * -0.36651292058166435
def skewness_extreme_value(_a):
    return 1.1395470994046486
def kurtosis_extreme_value(_a):
    return 5.4
def kurtosis_excess_extreme_value(_a):
    return 2.4

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_finite, check_probability, check_x_3
from ..special_functions.expm1 import expm1
from ..special_functions.log1p import log1p
from ..tools.precision import log_max_value
