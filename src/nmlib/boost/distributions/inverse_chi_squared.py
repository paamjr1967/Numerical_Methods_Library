"""inverse_chi_squared

Copyright John Maddock 2010.
Copyright Paul A. Bristow 2010.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/inverse_chi_squared.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

def check_inverse_chi_squared(function, degrees_of_freedom, scale, result):
    return check_scale(function, scale, result) and check_df(function, degrees_of_freedom, result)
class inverse_chi_squared_distribution():
    def __init__(self):
        self.m_df = 0.0
        self.m_scale = 0.0
    def init(self, df, l_scale):
        self.m_df = df
        self.m_scale = l_scale
        result = [0.0]
        check_df('boost::math::inverse_chi_squared_distribution<%1%>::inverse_chi_squared_distribution', self.m_df, (result, 0)) and check_scale('boost::math::inverse_chi_squared_distribution<%1%>::inverse_chi_squared_distribution', self.m_scale, (result, 0))
        return self
    def degrees_of_freedom(self):
        return self.m_df
    def scale(self):
        return self.m_scale
def support_inverse_chi_squared(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_inverse_chi_squared(dist, x):
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    error_result = [0.0]
    function = 'boost::math::pdf(const inverse_chi_squared_distribution<%1%>&, %1%)'
    if 0 == int(check_inverse_chi_squared(function, df, scale, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'inverse Chi Square parameter was %1%, but must be >= 0 !', x)
    if x == 0.0:
        return 0.0
    result = _div((df * scale)/2.0, x)
    if result < 2.2250738585072014e-308:
        return 0.0
    result = (gamma_p_derivative(df/2.0, result) * df * scale)/2.0
    if result != 0.0:
        result = _div(result, x * x)
    return result
def cdf_inverse_chi_squared(dist, x):
    function = 'boost::math::cdf(const inverse_chi_squared_distribution<%1%>&, %1%)'
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    error_result = [0.0]
    if 0 == int(check_inverse_chi_squared(function, df, scale, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'inverse Chi Square parameter was %1%, but must be >= 0 !', x)
    if x == 0.0:
        return 0.0
    return gamma_q(df/2.0, _div(df * (scale/2.0), x))
def quantile_inverse_chi_squared(dist, p):
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    function = 'boost::math::quantile(const inverse_chi_squared_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if 0 == int(check_df(function, df, (error_result, 0))) and check_probability(function, p, (error_result, 0)):
        return error_result[0]
    if 0 == int(check_probability(function, p, (error_result, 0))):
        return error_result[0]
    result = gamma_q_inv(df/2.0, p)
    if result == 0.0:
        return _raise_overflow_error(function, 'Random variable is infinite.')
    result = _div(df * (scale/2.0), result)
    return result
def cdf_inverse_chi_squared_complement(c):
    df = c.dist.degrees_of_freedom()
    scale = c.dist.scale()
    x = c.param
    function = 'boost::math::cdf(const inverse_chi_squared_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if 0 == int(check_df(function, df, (error_result, 0))):
        return error_result[0]
    if x == 0.0:
        return 1.0
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'inverse Chi Square parameter was %1%, but must be > 0 !', x)
    return gamma_p(df/2.0, _div((df * scale)/2.0, x))
def logcdf_inverse_chi_squared(dist, x):
    function = 'boost::math::logcdf(const inverse_chi_squared_distribution<%1%>&, %1%)'
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    error_result = [0.0]
    if 0 == int(check_inverse_chi_squared(function, df, scale, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'inverse Chi Square parameter was %1%, but must be >= 0 !', x)
    if x == 0.0:
        return _log(0.0)
    return lgamma_q(df/2.0, _div(df * (scale/2.0), x))
def quantile_inverse_chi_squared_complement(c):
    df = c.dist.degrees_of_freedom()
    scale = c.dist.scale()
    q = c.param
    function = 'boost::math::quantile(const inverse_chi_squared_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if 0 == int(check_df(function, df, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_probability(function, q, (error_result, 0))):
        return error_result[0]
    result = gamma_p_inv(df/2.0, q)
    if result == 0.0:
        return _raise_overflow_error(function, 'Random variable is infinite.')
    result = _div((df * scale)/2.0, result)
    return result
def mean_inverse_chi_squared(dist):
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    function = 'boost::math::mean(const inverse_chi_squared_distribution<%1%>&)'
    if df <= 2.0:
        return _raise_domain_error(function, 'inverse Chi-Squared distribution only has a mean for degrees of freedom > 2, but got degrees of freedom = %1%.', df)
    return _div(df * scale, df - 2.0)
def variance_inverse_chi_squared(dist):
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    function = 'boost::math::variance(const inverse_chi_squared_distribution<%1%>&)'
    if df <= 4.0:
        return _raise_domain_error(function, 'inverse Chi-Squared distribution only has a variance for degrees of freedom > 4, but got degrees of freedom = %1%.', df)
    return _div(2.0 * df * df * scale * scale, (df - 2.0) * (df - 2.0) * (df - 4.0))
def mode_inverse_chi_squared(dist):
    df = dist.degrees_of_freedom()
    scale = dist.scale()
    function = 'boost::math::mode(const inverse_chi_squared_distribution<%1%>&)'
    if df < 0.0:
        return _raise_domain_error(function, 'inverse Chi-Squared distribution only has a mode for degrees of freedom >= 0, but got degrees of freedom = %1%.', df)
    return _div(df * scale, df + 2.0)
def skewness_inverse_chi_squared(dist):
    df = dist.degrees_of_freedom()
    function = 'boost::math::skewness(const inverse_chi_squared_distribution<%1%>&)'
    if df <= 6.0:
        return _raise_domain_error(function, 'inverse Chi-Squared distribution only has a skewness for degrees of freedom > 6, but got degrees of freedom = %1%.', df)
    return _div(4.0 * _sqrt(2.0 * (df - 4.0)), df - 6.0)
def kurtosis_inverse_chi_squared(dist):
    df = dist.degrees_of_freedom()
    function = 'boost::math::kurtosis(const inverse_chi_squared_distribution<%1%>&)'
    if df <= 8.0:
        return _raise_domain_error(function, 'inverse Chi-Squared distribution only has a kurtosis for degrees of freedom > 8, but got degrees of freedom = %1%.', df)
    return kurtosis_excess_inverse_chi_squared(dist) + 3.0
def kurtosis_excess_inverse_chi_squared(dist):
    df = dist.degrees_of_freedom()
    function = 'boost::math::kurtosis(const inverse_chi_squared_distribution<%1%>&)'
    if df <= 8.0:
        return _raise_domain_error(function, 'inverse Chi-Squared distribution only has a kurtosis excess for degrees of freedom > 8, but got degrees of freedom = %1%.', df)
    return _div(12.0 * (5.0 * df - 22.0), (df - 6.0) * (df - 8.0))

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_df, check_probability, check_scale
from ..special_functions.detail.igamma_inverse import gamma_p_inv, gamma_q_inv
from ..special_functions.gamma import gamma_p, gamma_p_derivative, gamma_q, lgamma_q
