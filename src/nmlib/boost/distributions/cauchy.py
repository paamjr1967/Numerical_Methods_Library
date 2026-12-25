"""cauchy

Copyright John Maddock 2006, 2007.
Copyright Paul A. Bristow 2007.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/cauchy.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

def cdf_imp(dist, x, complement):
    function = 'boost::math::cdf(cauchy<%1%>&, %1%)'
    result = [0.0]
    location = dist.location()
    scale = dist.scale()
    if not check_location(function, location, (result, 0)):
        return result[0]
    if not check_scale(function, scale, (result, 0)):
        return result[0]
    if True and x == _inf:
        return float(0 if complement else 1)
    if True and x == -_inf:
        return float(1 if complement else 0)
    if not check_x_3(function, x, (result, 0)):
        return result[0]
    x_std = _div(float(1 if complement else -1) * (x - location), scale)
    return _atan2(1.0, x_std)/3.141592653589793
def quantile_imp_cauchy(dist, p, complement):
    function = 'boost::math::quantile(cauchy<%1%>&, %1%)'
    result = [0.0]
    location = dist.location()
    scale = dist.scale()
    if not check_location(function, location, (result, 0)):
        return result[0]
    if not check_scale(function, scale, (result, 0)):
        return result[0]
    if not check_probability(function, p, (result, 0)):
        return result[0]
    if p == 1.0:
        return float(-1 if complement else 1) * _raise_overflow_error(function, None)
    if p == 0.0:
        return float(1 if complement else -1) * _raise_overflow_error(function, None)
    if p > 0.5:
        p = p - 1.0
    if p == 0.5:
        return location
    result[0] = _div(-scale, _tan(3.141592653589793 * p))
    return location - result[0] if complement else location + result[0]
class cauchy_distribution():
    def __init__(self):
        self.m_a = 0.0
        self.m_hg = 0.0
    def init(self, l_location, l_scale):
        self.m_a = l_location
        self.m_hg = l_scale
        function = 'boost::math::cauchy_distribution<%1%>::cauchy_distribution'
        result = [0.0]
        check_location(function, l_location, (result, 0))
        check_scale(function, l_scale, (result, 0))
        return self
    def location(self):
        return self.m_a
    def scale(self):
        return self.m_hg
def support_cauchy(_a):
    return [-_inf, _inf]
def pdf_cauchy(dist, x):
    function = 'boost::math::pdf(cauchy<%1%>&, %1%)'
    result = [0.0]
    location = dist.location()
    scale = dist.scale()
    if not check_scale(function, scale, (result, 0)):
        return result[0]
    if not check_location(function, location, (result, 0)):
        return result[0]
    if _isinf(x):
        return 0.0
    if not check_x_3(function, x, (result, 0)):
        return result[0]
    xs = _div(x - location, scale)
    result[0] = _div(1.0, 3.141592653589793 * scale * (1.0 + xs * xs))
    return result[0]
def cdf_cauchy(dist, x):
    return cdf_imp(dist, x, False)
def quantile_cauchy(dist, p):
    return quantile_imp_cauchy(dist, p, False)
def cdf_cauchy_complement(c):
    return cdf_imp(c.dist, c.param, True)
def quantile_cauchy_complement(c):
    return quantile_imp_cauchy(c.dist, c.param, True)
def mean_cauchy(_a):
    return _raise_domain_error('boost::math::mean(cauchy<%1%>&)', 'The Cauchy distribution does not have a mean: the only possible return value is %1%.', _nan)
def variance_cauchy(_a):
    return _raise_domain_error('boost::math::variance(cauchy<%1%>&)', 'The Cauchy distribution does not have a variance: the only possible return value is %1%.', _nan)
def mode_cauchy(dist):
    return dist.location()
def median_cauchy(dist):
    return dist.location()
def skewness_cauchy(_a):
    return _raise_domain_error('boost::math::skewness(cauchy<%1%>&)', 'The Cauchy distribution does not have a skewness: the only possible return value is %1%.', _nan)
def kurtosis_cauchy(_a):
    return _raise_domain_error('boost::math::kurtosis(cauchy<%1%>&)', 'The Cauchy distribution does not have a kurtosis: the only possible return value is %1%.', _nan)
def kurtosis_excess_cauchy(_a):
    return _raise_domain_error('boost::math::kurtosis_excess(cauchy<%1%>&)', 'The Cauchy distribution does not have a kurtosis: the only possible return value is %1%.', _nan)

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
