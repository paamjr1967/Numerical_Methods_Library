"""arcsine

Copyright John Maddock 2014.
Copyright Paul A. Bristow 2014.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/arcsine.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_x_min(function, x, result):
    if not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'x_min argument is %1%, but must be finite !', x)
        return False
    return True
def check_x_max(function, x, result):
    if not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'x_max argument is %1%, but must be finite !', x)
        return False
    return True
def check_x_minmax(function, x_min, x_max, result):
    if x_min >= x_max:
        msg = 'x_max argument is %1%, but must be > x_min'
        result[0][result[1]] = _raise_domain_error(function, msg, x_max)
        return False
    return True
def check_prob(function, p, result):
    if (p < 0.0 or p > 1.0) or not _isfinite(p):
        result[0][result[1]] = _raise_domain_error(function, 'Probability argument is %1%, but must be >= 0 and <= 1 !', p)
        return False
    return True
def check_x(function, x_min, x_max, x, result):
    if not _isfinite(x):
        result[0][result[1]] = _raise_domain_error(function, 'x argument is %1%, but must be finite !', x)
        return False
    if x < x_min or x > x_max:
        result[0][result[1]] = _raise_domain_error(function, 'x argument is %1%, but must be x_min < x < x_max !', x)
        return False
    return True
def check_dist(function, x_min, x_max, result):
    return (check_x_min(function, x_min, result) and check_x_max(function, x_max, result)) and check_x_minmax(function, x_min, x_max, result)
def check_dist_and_x(function, x_min, x_max, x, result):
    return check_dist(function, x_min, x_max, result) and check_x(function, x_min, x_max, x, result)
def check_dist_and_prob(function, x_min, x_max, p, result):
    return check_dist(function, x_min, x_max, result) and check_prob(function, p, result)
def arcsine_mean(x_min, x_max):
    return (x_min + x_max)/2.0
def arcsine_variance(x_min, x_max):
    return ((x_max - x_min) * (x_max - x_min))/8.0
def arcsine_pdf(x, x_min, x_max):
    return _div(1.0, 3.141592653589793 * _sqrt((x - x_min) * (x_max - x)))
def arcsine_cdf(x, x_min, x_max):
    if x == x_min:
        return 0.0
    elif x == x_max:
        return 1.0
    return (2.0 * _asin(_sqrt(_div(x - x_min, x_max - x_min))))/3.141592653589793
def arcsine_ccdf(x, x_min, x_max):
    if x == x_min:
        return 1.0
    elif x == x_max:
        return 0.0
    return (2.0 * _acos(_sqrt(_div(x - x_min, x_max - x_min))))/3.141592653589793
def arcsine_quantile(p, x_min, x_max):
    if p == 0.0:
        return 0.0
    if p == 1.0:
        return 1.0
    sin2hpip = _sin(1.5707963267948966 * p)
    sin2hpip2 = sin2hpip * sin2hpip
    return -x_min * sin2hpip2 + x_min + x_max * sin2hpip2
def arcsine_cquantile(q, x_min, x_max):
    if q == 1.0:
        return 0.0
    if q == 0.0:
        return 1.0
    cos2hpip = _cos(1.5707963267948966 * q)
    cos2hpip2 = cos2hpip * cos2hpip
    return -x_min * cos2hpip2 + x_min + x_max * cos2hpip2
class arcsine_distribution():
    def __init__(self):
        self.m_x_min = 0.0
        self.m_x_max = 0.0
    def init(self, x_min, x_max):
        self.m_x_min = x_min
        self.m_x_max = x_max
        result = [0.0]
        check_dist('boost::math::arcsine_distribution<%1%>::arcsine_distribution', self.m_x_min, self.m_x_max, (result, 0))
        return self
    def x_min(self):
        return self.m_x_min
    def x_max(self):
        return self.m_x_max
def support_arcsine(dist):
    return [dist.x_min(), dist.x_max()]
def mean_arcsine(dist):
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist('boost::math::mean(arcsine_distribution<%1%> const&, %1% )', x_min, x_max, (result, 0)):
        return result[0]
    return arcsine_mean(x_min, x_max)
def variance_arcsine(dist):
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist('boost::math::variance(arcsine_distribution<%1%> const&, %1% )', x_min, x_max, (result, 0)):
        return result[0]
    return arcsine_variance(x_min, x_max)
def mode_arcsine(_a):
    return _raise_domain_error('boost::math::mode(arcsine_distribution<%1%>&)', 'The arcsine distribution has two modes at x_min and x_max: so the return value is %1%.', _nan)
def median_arcsine(dist):
    x_min = dist.x_min()
    x_max = dist.x_max()
    result = [0.0]
    if not check_dist('boost::math::median(arcsine_distribution<%1%> const&, %1% )', x_min, x_max, (result, 0)):
        return result[0]
    return arcsine_mean(x_min, x_max)
def skewness_arcsine(dist):
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist('boost::math::skewness(arcsine_distribution<%1%> const&, %1% )', x_min, x_max, (result, 0)):
        return result[0]
    return 0.0
def kurtosis_excess_arcsine(dist):
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist('boost::math::kurtosis_excess(arcsine_distribution<%1%> const&, %1% )', x_min, x_max, (result, 0)):
        return result[0]
    return -1.5
def kurtosis_arcsine(dist):
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist('boost::math::kurtosis(arcsine_distribution<%1%> const&, %1% )', x_min, x_max, (result, 0)):
        return result[0]
    return 1.5
def pdf_arcsine(dist, xx):
    x_min = dist.x_min()
    x_max = dist.x_max()
    x = xx
    result = [0.0]
    if not check_dist_and_x('boost::math::pdf(arcsine_distribution<%1%> const&, %1%)', x_min, x_max, x, (result, 0)):
        return result[0]
    return arcsine_pdf(x, x_min, x_max)
def cdf_arcsine(dist, x):
    x_min = dist.x_min()
    x_max = dist.x_max()
    result = [0.0]
    if not check_dist_and_x('boost::math::cdf(arcsine_distribution<%1%> const&, %1%)', x_min, x_max, x, (result, 0)):
        return result[0]
    return arcsine_cdf(x, x_min, x_max)
def cdf_arcsine_complement(c):
    x = c.param
    dist = c.dist
    x_min = dist.x_min()
    x_max = dist.x_max()
    result = [0.0]
    if not check_dist_and_x('boost::math::cdf(arcsine_distribution<%1%> const&, %1%)', x_min, x_max, x, (result, 0)):
        return result[0]
    return arcsine_ccdf(x, x_min, x_max)
def quantile_arcsine(dist, p):
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist_and_prob('boost::math::quantile(arcsine_distribution<%1%> const&, %1%)', x_min, x_max, p, (result, 0)):
        return result[0]
    return arcsine_quantile(p, x_min, x_max)
def quantile_arcsine_complement(c):
    q = c.param
    dist = c.dist
    result = [0.0]
    x_min = dist.x_min()
    x_max = dist.x_max()
    if not check_dist_and_prob('boost::math::quantile(arcsine_distribution<%1%> const&, %1%)', x_min, x_max, q, (result, 0)):
        return result[0]
    return arcsine_cquantile(q, x_min, x_max)
