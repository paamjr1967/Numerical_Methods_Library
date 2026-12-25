"""chi_squared

Copyright John Maddock 2006, 2007.
Copyright Paul A. Bristow 2008, 2010.

Translated from boost/math/distributions/chi_squared.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

class chi_squared_distribution():
    def __init__(self):
        self.m_df = 0.0
    def init(self, i):
        self.m_df = i
        result = [0.0]
        check_df('boost::math::chi_squared_distribution<%1%>::chi_squared_distribution', self.m_df, (result, 0))
        return self
    def degrees_of_freedom(self):
        return self.m_df
class chi_squared_distribution_2():
    def __init__(self, i):
        self.m_df = i
        result = [0.0]
        check_df('boost::math::chi_squared_distribution<%1%>::chi_squared_distribution', self.m_df, (result, 0))
    def degrees_of_freedom(self):
        return self.m_df
def support_chi_squared(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_chi_squared(dist, chi_square):
    degrees_of_freedom = dist.degrees_of_freedom()
    error_result = [0.0]
    function = 'boost::math::pdf(const chi_squared_distribution<%1%>&, %1%)'
    if not check_df(function, degrees_of_freedom, (error_result, 0)):
        return error_result[0]
    if chi_square < 0.0 or not _isfinite(chi_square):
        return _raise_domain_error(function, 'Chi Square parameter was %1%, but must be > 0 !', chi_square)
    if chi_square == 0.0:
        if degrees_of_freedom < 2.0:
            return _raise_overflow_error(function, None)
        if degrees_of_freedom == 2.0:
            return 0.5
        return 0.0
    return gamma_p_derivative(degrees_of_freedom/2.0, chi_square/2.0)/2.0
def cdf_chi_squared(dist, chi_square):
    degrees_of_freedom = dist.degrees_of_freedom()
    error_result = [0.0]
    function = 'boost::math::cdf(const chi_squared_distribution<%1%>&, %1%)'
    if not check_df(function, degrees_of_freedom, (error_result, 0)):
        return error_result[0]
    if chi_square < 0.0 or not _isfinite(chi_square):
        return _raise_domain_error(function, 'Chi Square parameter was %1%, but must be > 0 !', chi_square)
    return gamma_p(degrees_of_freedom/2.0, chi_square/2.0)
def cdf_chi_squared_2(dist, chi_square):
    degrees_of_freedom = dist.degrees_of_freedom()
    error_result = [0.0]
    function = 'boost::math::cdf(const chi_squared_distribution<%1%>&, %1%)'
    if not check_df(function, degrees_of_freedom, (error_result, 0)):
        return error_result[0]
    if chi_square < 0.0 or not _isfinite(chi_square):
        return _raise_domain_error(function, 'Chi Square parameter was %1%, but must be > 0 !', chi_square)
    return gamma_p(degrees_of_freedom/2.0, chi_square/2.0)
def quantile_chi_squared(dist, p):
    degrees_of_freedom = dist.degrees_of_freedom()
    function = 'boost::math::quantile(const chi_squared_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if 0 == int(check_df(function, degrees_of_freedom, (error_result, 0)) and check_probability(function, p, (error_result, 0))):
        return error_result[0]
    return 2.0 * gamma_p_inv(degrees_of_freedom/2.0, p)
def cdf_chi_squared_complement(c):
    degrees_of_freedom = c.dist.degrees_of_freedom()
    chi_square = c.param
    function = 'boost::math::cdf(const chi_squared_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if not check_df(function, degrees_of_freedom, (error_result, 0)):
        return error_result[0]
    if chi_square < 0.0 or not _isfinite(chi_square):
        return _raise_domain_error(function, 'Chi Square parameter was %1%, but must be > 0 !', chi_square)
    return gamma_q(degrees_of_freedom/2.0, chi_square/2.0)
def logcdf_chi_squared(dist, chi_square):
    degrees_of_freedom = dist.degrees_of_freedom()
    error_result = [0.0]
    function = 'boost::math::logcdf(const chi_squared_distribution<%1%>&, %1%)'
    if not check_df(function, degrees_of_freedom, (error_result, 0)):
        return error_result[0]
    if chi_square < 0.0 or not _isfinite(chi_square):
        return _raise_domain_error(function, 'Chi Square parameter was %1%, but must be > 0 !', chi_square)
    return lgamma_p(degrees_of_freedom/2.0, chi_square/2.0)
def quantile_chi_squared_complement(c):
    degrees_of_freedom = c.dist.degrees_of_freedom()
    q = c.param
    function = 'boost::math::quantile(const chi_squared_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if not (check_df(function, degrees_of_freedom, (error_result, 0)) and check_probability(function, q, (error_result, 0))):
        return error_result[0]
    return 2.0 * gamma_q_inv(degrees_of_freedom/2.0, q)
def mean_chi_squared(dist):
    return dist.degrees_of_freedom()
def variance_chi_squared(dist):
    return 2.0 * dist.degrees_of_freedom()
def mode_chi_squared(dist):
    df = dist.degrees_of_freedom()
    function = 'boost::math::mode(const chi_squared_distribution<%1%>&)'
    if df < 2.0:
        return _raise_domain_error(function, 'Chi-Squared distribution only has a mode for degrees of freedom >= 2, but got degrees of freedom = %1%.', df)
    return df - 2.0
def skewness_chi_squared(dist):
    df = dist.degrees_of_freedom()
    return _sqrt(_div(8.0, df))
def kurtosis_chi_squared(dist):
    df = dist.degrees_of_freedom()
    return 3.0 + _div(12.0, df)
def kurtosis_excess_chi_squared(dist):
    df = dist.degrees_of_freedom()
    return _div(12.0, df)
class df_estimator():
    def __init__(self, a, b, variance, delta):
        self.alpha = a
        self.beta = b
        self.ratio = _div(delta, variance)
    def __call__(self, df):
        if df <= 2.2250738585072014e-308:
            return 1.0
        cs = chi_squared_distribution().init(df)
        result = 0.0
        if self.ratio > 0.0:
            r = 1.0 + self.ratio
            result = cdf_chi_squared(cs, _div(quantile_chi_squared_complement(complement(cs, self.alpha)), r)) - self.beta
        else:
            r2 = 1.0 + self.ratio
            result = cdf_chi_squared_complement(complement(cs, _div(quantile_chi_squared(cs, self.alpha), r2))) - self.beta
        return result
def chi_squared_distribution_find_degrees_of_freedom(difference_from_variance, alpha, beta, variance, hint):
    function = 'boost::math::chi_squared_distribution<%1%>::find_degrees_of_freedom(%1%,%1%,%1%,%1%,%1%)'
    error_result = [0.0]
    if not (check_probability(function, alpha, (error_result, 0)) and check_probability(function, beta, (error_result, 0))):
        return error_result[0]
    if hint <= 0.0:
        hint = 1.0
    f = df_estimator(alpha, beta, variance, difference_from_variance)
    tol = eps_tolerance(53)
    max_iter = [200]
    r = bracket_and_solve_root_3(_cp(f), hint, 2.0, False, _cp(tol), (max_iter, 0))
    result = r[0] + (r[1] - r[0])/2.0
    if max_iter[0] >= 200:
        _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to how many degrees of freedom are required or the answer is infinite.  Current best guess is %1%', result)
    return result

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_df, check_probability
from ..special_functions.detail.igamma_inverse import gamma_p_inv, gamma_q_inv
from ..special_functions.gamma import gamma_p, gamma_p_derivative, gamma_q, lgamma_p
from ..tools.toms748_solve import bracket_and_solve_root_3, eps_tolerance
