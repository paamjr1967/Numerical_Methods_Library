"""normal

Copyright John Maddock 2006, 2007.
Copyright Paul A. Bristow 2006, 2007.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/normal.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

class normal_distribution():
    def __init__(self):
        self.m_mean = 0.0
        self.m_sd = 0.0
    def init(self, l_mean, sd):
        self.m_mean = l_mean
        self.m_sd = sd
        function = 'boost::math::normal_distribution<%1%>::normal_distribution'
        result = [0.0]
        check_scale(function, sd, (result, 0))
        check_location(function, l_mean, (result, 0))
        return self
    def mean(self):
        return self.m_mean
    def standard_deviation(self):
        return self.m_sd
class normal_distribution_2():
    def __init__(self, l_mean, sd):
        self.m_mean = l_mean
        self.m_sd = sd
        function = 'boost::math::normal_distribution<%1%>::normal_distribution'
        result = [0.0]
        check_scale(function, sd, (result, 0))
        check_location(function, l_mean, (result, 0))
    def mean(self):
        return self.m_mean
    def standard_deviation(self):
        return self.m_sd
def support_normal(_a):
    return [-_inf, _inf]
def pdf_normal(dist, x):
    sd = dist.standard_deviation()
    mean = dist.mean()
    function = 'boost::math::pdf(const normal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if _isinf(x):
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    exponent = x - mean
    exponent *= -exponent
    exponent = _div(exponent, 2.0 * sd * sd)
    result[0] = _exp(exponent)
    result[0] = _div(result[0], sd * _sqrt(6.283185307179586))
    return result[0]
def logpdf_normal(dist, x):
    sd = dist.standard_deviation()
    mean = dist.mean()
    function = 'boost::math::logpdf(const normal_distribution<%1%>&, %1%)'
    result = [-_inf]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if _isinf(x):
        return result[0]
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    pi = 3.141592653589793
    half = 0.5
    result[0] = -_log(sd) - 0.5 * _log(6.283185307179586) - _div((x - mean) * (x - mean), 2.0 * sd * sd)
    return result[0]
def cdf_normal(dist, x):
    sd = dist.standard_deviation()
    mean = dist.mean()
    function = 'boost::math::cdf(const normal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 0.0
        return 1.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    diff = _div(x - mean, sd * 1.4142135623730951)
    result[0] = erfc(-diff)/2.0
    return result[0]
def cdf_normal_2(dist, x):
    sd = dist.standard_deviation()
    mean = dist.mean()
    function = 'boost::math::cdf(const normal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 0.0
        return 1.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    diff = _div(x - mean, sd * 1.4142135623730951)
    result[0] = erfc(-diff)/2.0
    return result[0]
def quantile_normal(dist, p):
    sd = dist.standard_deviation()
    mean = dist.mean()
    function = 'boost::math::quantile(const normal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    result[0] = erfc_inv(2.0 * p)
    result[0] = -result[0]
    result[0] *= sd * 1.4142135623730951
    result[0] += mean
    return result[0]
def quantile_normal_2(dist, p):
    sd = dist.standard_deviation()
    mean = dist.mean()
    function = 'boost::math::quantile(const normal_distribution<%1%>&, %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    result[0] = erfc_inv_2(2.0 * p)
    result[0] = -result[0]
    result[0] *= sd * 1.4142135623730951
    result[0] += mean
    return result[0]
def cdf_normal_complement(c):
    sd = c.dist.standard_deviation()
    mean = c.dist.mean()
    x = c.param
    function = 'boost::math::cdf(const complement(normal_distribution<%1%>&), %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    if _isinf(x):
        if x < 0.0:
            return 1.0
        return 0.0
    if 0 == int(check_x_3(function, x, (result, 0))):
        return result[0]
    diff = _div(x - mean, sd * 1.4142135623730951)
    result[0] = erfc(diff)/2.0
    return result[0]
def quantile_normal_complement(c):
    sd = c.dist.standard_deviation()
    mean = c.dist.mean()
    function = 'boost::math::quantile(const complement(normal_distribution<%1%>&), %1%)'
    result = [0.0]
    if 0 == int(check_scale(function, sd, (result, 0))):
        return result[0]
    if 0 == int(check_location(function, mean, (result, 0))):
        return result[0]
    q = c.param
    if 0 == int(check_probability(function, q, (result, 0))):
        return result[0]
    result[0] = erfc_inv(2.0 * q)
    result[0] *= sd * 1.4142135623730951
    result[0] += mean
    return result[0]
def mean_normal(dist):
    return dist.mean()
def standard_deviation_normal(dist):
    return dist.standard_deviation()
def mode_normal(dist):
    return dist.mean()
def median_normal(dist):
    return dist.mean()
def skewness_normal(_a):
    return 0.0
def kurtosis_normal(_a):
    return 3.0
def kurtosis_excess_normal(_a):
    return 0.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_scale, check_x_3
from ..special_functions.detail.erf_inv import erfc_inv, erfc_inv_2
from ..special_functions.erf import erfc
