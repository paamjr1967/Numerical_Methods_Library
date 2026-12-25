"""uniform

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/uniform.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_uniform_lower(function, lower, result):
    if _isfinite(lower):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'Lower parameter is %1%, but must be finite!', lower)
    return False
def check_uniform_upper(function, upper, result):
    if _isfinite(upper):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'Upper parameter is %1%, but must be finite!', upper)
    return False
def check_uniform_x(function, x, result):
    if _isfinite(x):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'x parameter is %1%, but must be finite!', x)
    return False
def check_uniform(function, lower, upper, result):
    if int(check_uniform_lower(function, lower, result)) == 0 or int(check_uniform_upper(function, upper, result)) == 0:
        return False
    if lower >= upper:
        result[0][result[1]] = _raise_domain_error(function, 'lower parameter is %1%, but must be less than upper!', lower)
        return False
    return True
class uniform_distribution():
    def __init__(self):
        self.m_lower = 0.0
        self.m_upper = 0.0
    def init(self, l_lower, l_upper):
        self.m_lower = l_lower
        self.m_upper = l_upper
        result = [0.0]
        check_uniform('boost::math::uniform_distribution<%1%>::uniform_distribution', l_lower, l_upper, (result, 0))
        return self
    def lower(self):
        return self.m_lower
    def upper(self):
        return self.m_upper
def support_uniform(dist):
    return [dist.lower(), dist.upper()]
def pdf_uniform(dist, x):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::pdf(const uniform_distribution<%1%>&, %1%)', lower, upper, (result, 0))):
        return result[0]
    if 0 == int(check_uniform_x('boost::math::pdf(const uniform_distribution<%1%>&, %1%)', x, (result, 0))):
        return result[0]
    if x < lower or x > upper:
        return 0.0
    return _div(1.0, upper - lower)
def cdf_uniform(dist, x):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::cdf(const uniform_distribution<%1%>&, %1%)', lower, upper, (result, 0))):
        return result[0]
    if 0 == int(check_uniform_x('boost::math::cdf(const uniform_distribution<%1%>&, %1%)', x, (result, 0))):
        return result[0]
    if x < lower:
        return 0.0
    if x > upper:
        return 1.0
    return _div(x - lower, upper - lower)
def quantile_uniform(dist, p):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::quantile(const uniform_distribution<%1%>&, %1%)', lower, upper, (result, 0))):
        return result[0]
    if 0 == int(check_probability('boost::math::quantile(const uniform_distribution<%1%>&, %1%)', p, (result, 0))):
        return result[0]
    if p == 0.0:
        return lower
    if p == 1.0:
        return upper
    return p * (upper - lower) + lower
def cdf_uniform_complement(c):
    lower = c.dist.lower()
    upper = c.dist.upper()
    x = c.param
    result = [0.0]
    if 0 == int(check_uniform('boost::math::cdf(const uniform_distribution<%1%>&, %1%)', lower, upper, (result, 0))):
        return result[0]
    if 0 == int(check_uniform_x('boost::math::cdf(const uniform_distribution<%1%>&, %1%)', x, (result, 0))):
        return result[0]
    if x < lower:
        return 1.0
    if x > upper:
        return 0.0
    return _div(upper - x, upper - lower)
def quantile_uniform_complement(c):
    lower = c.dist.lower()
    upper = c.dist.upper()
    q = c.param
    result = [0.0]
    if 0 == int(check_uniform('boost::math::quantile(const uniform_distribution<%1%>&, %1%)', lower, upper, (result, 0))):
        return result[0]
    if 0 == int(check_probability('boost::math::quantile(const uniform_distribution<%1%>&, %1%)', q, (result, 0))):
        return result[0]
    if q == 0.0:
        return upper
    if q == 1.0:
        return lower
    return -q * (upper - lower) + upper
def mean_uniform(dist):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::mean(const uniform_distribution<%1%>&)', lower, upper, (result, 0))):
        return result[0]
    return (lower + upper)/2.0
def variance_uniform(dist):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::variance(const uniform_distribution<%1%>&)', lower, upper, (result, 0))):
        return result[0]
    return ((upper - lower) * (upper - lower))/12.0
def mode_uniform(dist):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::mode(const uniform_distribution<%1%>&)', lower, upper, (result, 0))):
        return result[0]
    result[0] = lower
    return result[0]
def median_uniform(dist):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::median(const uniform_distribution<%1%>&)', lower, upper, (result, 0))):
        return result[0]
    return (lower + upper)/2.0
def skewness_uniform(dist):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::skewness(const uniform_distribution<%1%>&)', lower, upper, (result, 0))):
        return result[0]
    return 0.0
def kurtosis_excess_uniform(dist):
    lower = dist.lower()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_uniform('boost::math::kurtosis_excess(const uniform_distribution<%1%>&)', lower, upper, (result, 0))):
        return result[0]
    return -1.2
def kurtosis_uniform(dist):
    return kurtosis_excess_uniform(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability
