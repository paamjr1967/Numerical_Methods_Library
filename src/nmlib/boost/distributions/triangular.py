"""triangular

Copyright John Maddock 2006, 2007.
Copyright Paul A. Bristow 2006, 2007.

Translated from boost/math/distributions/triangular.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_triangular_lower(function, lower, result):
    if _isfinite(lower):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'Lower parameter is %1%, but must be finite!', lower)
    return False
def check_triangular_mode(function, mode, result):
    if _isfinite(mode):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'Mode parameter is %1%, but must be finite!', mode)
    return False
def check_triangular_upper(function, upper, result):
    if _isfinite(upper):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'Upper parameter is %1%, but must be finite!', upper)
    return False
def check_triangular_x(function, x, result):
    if _isfinite(x):
        return True
    result[0][result[1]] = _raise_domain_error(function, 'x parameter is %1%, but must be finite!', x)
    return False
def check_triangular(function, lower, mode, upper, result):
    if (int(check_triangular_lower(function, lower, result)) == 0 or int(check_triangular_mode(function, mode, result)) == 0) or int(check_triangular_upper(function, upper, result)) == 0:
        return False
    if lower >= upper:
        result[0][result[1]] = _raise_domain_error(function, 'lower parameter is %1%, but must be less than upper!', lower)
        return False
    if mode < lower:
        result[0][result[1]] = _raise_domain_error(function, 'mode parameter is %1%, but must be >= than lower!', lower)
        return False
    if mode > upper:
        result[0][result[1]] = _raise_domain_error(function, 'mode parameter is %1%, but must be <= than upper!', upper)
        return False
    return True
class triangular_distribution():
    def __init__(self):
        self.m_lower = 0.0
        self.m_mode = 0.0
        self.m_upper = 0.0
    def init(self, l_lower, l_mode, l_upper):
        self.m_lower = l_lower
        self.m_mode = l_mode
        self.m_upper = l_upper
        result = [0.0]
        check_triangular('boost::math::triangular_distribution<%1%>::triangular_distribution', l_lower, l_mode, l_upper, (result, 0))
        return self
    def lower(self):
        return self.m_lower
    def mode(self):
        return self.m_mode
    def upper(self):
        return self.m_upper
def support_triangular(dist):
    return [dist.lower(), dist.upper()]
def pdf_triangular(dist, x):
    function = 'boost::math::pdf(const triangular_distribution<%1%>&, %1%)'
    lower = dist.lower()
    mode = dist.mode()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    if 0 == int(check_triangular_x(function, x, (result, 0))):
        return result[0]
    if x < lower or x > upper:
        return 0.0
    if x == lower:
        return _div(2.0, upper - lower) if mode == lower else 0.0
    if x == upper:
        return _div(2.0, upper - lower) if mode == upper else 0.0
    if x <= mode:
        return _div(2.0 * (x - lower), (upper - lower) * (mode - lower))
    return _div(2.0 * (upper - x), (upper - lower) * (upper - mode))
def cdf_triangular(dist, x):
    function = 'boost::math::cdf(const triangular_distribution<%1%>&, %1%)'
    lower = dist.lower()
    mode = dist.mode()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    if 0 == int(check_triangular_x(function, x, (result, 0))):
        return result[0]
    if x <= lower:
        return 0.0
    if x >= upper:
        return 1.0
    if x <= mode:
        return _div((x - lower) * (x - lower), (upper - lower) * (mode - lower))
    return 1.0 - _div((upper - x) * (upper - x), (upper - lower) * (upper - mode))
def quantile_triangular(dist, p):
    function = 'boost::math::quantile(const triangular_distribution<%1%>&, %1%)'
    lower = dist.lower()
    mode = dist.mode()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return lower
    if p == 1.0:
        return upper
    p0 = _div(mode - lower, upper - lower)
    q = 1.0 - p
    if p < p0:
        result[0] = _sqrt((upper - lower) * (mode - lower) * p) + lower
    elif p == p0:
        result[0] = mode
    else:
        result[0] = upper - _sqrt((upper - lower) * (upper - mode) * q)
    return result[0]
def cdf_triangular_complement(c):
    function = 'boost::math::cdf(const triangular_distribution<%1%>&, %1%)'
    lower = c.dist.lower()
    mode = c.dist.mode()
    upper = c.dist.upper()
    x = c.param
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    if 0 == int(check_triangular_x(function, x, (result, 0))):
        return result[0]
    if x <= lower:
        return 1.0
    if x >= upper:
        return 0.0
    if x <= mode:
        return 1.0 - _div((x - lower) * (x - lower), (upper - lower) * (mode - lower))
    return _div((upper - x) * (upper - x), (upper - lower) * (upper - mode))
def quantile_triangular_complement(c):
    function = 'boost::math::quantile(const triangular_distribution<%1%>&, %1%)'
    l = c.dist.lower()
    m = c.dist.mode()
    u = c.dist.upper()
    q = c.param
    result = [0.0]
    if 0 == int(check_triangular(function, l, m, u, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    if q == 0.0:
        return u
    if q == 1.0:
        return l
    lower = c.dist.lower()
    mode = c.dist.mode()
    upper = c.dist.upper()
    p = 1.0 - q
    p0 = _div(mode - lower, upper - lower)
    if p < p0:
        result[0] = _sqrt((upper - lower) * (mode - lower) * p) + lower
    elif p == p0:
        result[0] = mode
    else:
        result[0] = upper - _sqrt((upper - lower) * (upper - mode) * q)
    return result[0]
def mean_triangular(dist):
    function = 'boost::math::mean(const triangular_distribution<%1%>&)'
    lower = dist.lower()
    mode = dist.mode()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    return (lower + upper + mode)/3.0
def variance_triangular(dist):
    function = 'boost::math::mean(const triangular_distribution<%1%>&)'
    lower = dist.lower()
    mode = dist.mode()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    return (lower * lower + upper * upper + mode * mode - lower * upper - lower * mode - upper * mode)/18.0
def mode_triangular(dist):
    function = 'boost::math::mode(const triangular_distribution<%1%>&)'
    mode = dist.mode()
    result = [0.0]
    if 0 == int(check_triangular_mode(function, mode, (result, 0))):
        return result[0]
    return mode
def median_triangular(dist):
    function = 'boost::math::median(const triangular_distribution<%1%>&)'
    mode = dist.mode()
    result = [0.0]
    if 0 == int(check_triangular_mode(function, mode, (result, 0))):
        return result[0]
    lower = dist.lower()
    upper = dist.upper()
    if mode >= (upper + lower)/2.0:
        return lower + _sqrt((upper - lower) * (mode - lower))/1.4142135623730951
    return upper - _sqrt((upper - lower) * (upper - mode))/1.4142135623730951
def skewness_triangular(dist):
    function = 'boost::math::skewness(const triangular_distribution<%1%>&)'
    lower = dist.lower()
    mode = dist.mode()
    upper = dist.upper()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    return _div(1.4142135623730951 * (lower + upper - 2.0 * mode) * (2.0 * lower - upper - mode) * (lower - 2.0 * upper + mode), 5.0 * _pow(lower * lower + upper * upper + mode * mode - lower * upper - lower * mode - upper * mode, 1.5))
def kurtosis_triangular(dist):
    function = 'boost::math::kurtosis(const triangular_distribution<%1%>&)'
    lower = dist.lower()
    upper = dist.upper()
    mode = dist.mode()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    return 2.4
def kurtosis_excess_triangular(dist):
    function = 'boost::math::kurtosis_excess(const triangular_distribution<%1%>&)'
    lower = dist.lower()
    upper = dist.upper()
    mode = dist.mode()
    result = [0.0]
    if 0 == int(check_triangular(function, lower, mode, upper, (result, 0))):
        return result[0]
    return -0.6

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_probability
