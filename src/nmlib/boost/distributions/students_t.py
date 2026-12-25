"""students_t

Copyright John Maddock 2006.
Copyright Paul A. Bristow 2006, 2012, 2017.
Copyright Thomas Mang 2012.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/students_t.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf, _isnan

class students_t_distribution():
    def __init__(self):
        self.df_ = 0.0
    def init(self, df):
        self.df_ = df
        result = [0.0]
        check_df_gt0_to_inf('boost::math::students_t_distribution<%1%>::students_t_distribution', self.df_, (result, 0))
        return self
    def degrees_of_freedom(self):
        return self.df_
class students_t_distribution_2():
    def __init__(self, df):
        self.df_ = df
        result = [0.0]
        check_df_gt0_to_inf('boost::math::students_t_distribution<%1%>::students_t_distribution', self.df_, (result, 0))
    def degrees_of_freedom(self):
        return self.df_
def support_students_t(_a):
    return [-_inf, _inf]
def pdf_students_t(dist, x):
    error_result = [0.0]
    if 0 == int(check_x_not_NaN('boost::math::pdf(const students_t_distribution<%1%>&, %1%)', x, (error_result, 0))):
        return error_result[0]
    df = dist.degrees_of_freedom()
    if 0 == int(check_df_gt0_to_inf('boost::math::pdf(const students_t_distribution<%1%>&, %1%)', df, (error_result, 0))):
        return error_result[0]
    result = 0.0
    if _isinf(x):
        result = 0.0
        return result
    limit = 2.220446049250313e-16
    limit = _div(1.0, limit)
    if df > limit:
        n = normal_distribution().init(0.0, 1.0)
        result = pdf_normal(n, x)
    else:
        if abs(x) > _sqrt(1.7976931348623157e+308):
            return 0.0
        basem1 = _div(x * x, df)
        if basem1 < 0.125:
            result = _exp((-log1p(basem1) * (1.0 + df))/2.0)
        else:
            result = _pow(_div(1.0, 1.0 + basem1), (df + 1.0)/2.0)
        result = _div(result, _sqrt(df) * beta_4(df/2.0, 0.5))
    return result
def cdf_students_t(dist, x):
    error_result = [0.0]
    df = dist.degrees_of_freedom()
    if 0 == int(check_df_gt0_to_inf('boost::math::cdf(const students_t_distribution<%1%>&, %1%)', df, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_x_not_NaN('boost::math::cdf(const students_t_distribution<%1%>&, %1%)', x, (error_result, 0))):
        return error_result[0]
    if x == 0.0:
        return 0.5
    if _isinf(x):
        return 0.0 if x < 0.0 else 1.0
    limit = 2.220446049250313e-16
    limit = _div(1.0, limit)
    if df > limit:
        n = normal_distribution().init(0.0, 1.0)
        result = cdf_normal(n, x)
        return result
    if abs(x) > _sqrt(1.7976931348623157e+308):
        return 0.0 if x < 0.0 else 1.0
    x2 = x * x
    probability = 0.0
    if df > 2.0 * x2:
        z = _div(x2, df + x2)
        probability = ibetac(0.5, df/2.0, z)/2.0
    else:
        z2 = _div(df, df + x2)
        probability = ibeta(df/2.0, 0.5, z2)/2.0
    return 1.0 - probability if x > 0.0 else probability
def cdf_students_t_2(dist, x):
    error_result = [0.0]
    df = dist.degrees_of_freedom()
    if 0 == int(check_df_gt0_to_inf('boost::math::cdf(const students_t_distribution<%1%>&, %1%)', df, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_x_not_NaN('boost::math::cdf(const students_t_distribution<%1%>&, %1%)', x, (error_result, 0))):
        return error_result[0]
    if x == 0.0:
        return 0.5
    if _isinf(x):
        return 0.0 if x < 0.0 else 1.0
    limit = 2.220446049250313e-16
    limit = _div(1.0, limit)
    if df > limit:
        n = normal_distribution_2(0.0, 1.0)
        result = cdf_normal_2(n, x)
        return result
    if abs(x) > _sqrt(1.7976931348623157e+308):
        return 0.0 if x < 0.0 else 1.0
    x2 = x * x
    probability = 0.0
    if df > 2.0 * x2:
        z = _div(x2, df + x2)
        probability = ibetac(0.5, df/2.0, z)/2.0
    else:
        z2 = _div(df, df + x2)
        probability = ibeta(df/2.0, 0.5, z2)/2.0
    return 1.0 - probability if x > 0.0 else probability
def quantile_students_t(dist, p):
    probability = p
    df = dist.degrees_of_freedom()
    function = 'boost::math::quantile(const students_t_distribution<%1%>&, %1%)'
    error_result = [0.0]
    if 0 == int(check_df_gt0_to_inf(function, df, (error_result, 0)) and check_probability(function, probability, (error_result, 0))):
        return error_result[0]
    if probability == 0.0:
        return -_raise_overflow_error(function, None)
    if probability == 1.0:
        return _raise_overflow_error(function, None)
    if probability == 0.5:
        return 0.0
    return fast_students_t_quantile(df, probability)
def cdf_students_t_complement(c):
    return cdf_students_t(c.dist, -c.param)
def logcdf_students_t(dist, x):
    error_result = [0.0]
    df = dist.degrees_of_freedom()
    if 0 == int(check_df_gt0_to_inf('boost::math::logcdf(const students_t_distribution<%1%>&, %1%)', df, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_x_not_NaN('boost::math::logcdf(const students_t_distribution<%1%>&, %1%)', x, (error_result, 0))):
        return error_result[0]
    if x == 0.0:
        return -0.6931471805599453
    if _isinf(x):
        return _log(0.0) if x < 0.0 else 0.0
    if _isinf(df):
        return logcdf_normal(normal_distribution().init(0.0, 1.0), x)
    ax = abs(x)
    log_tail = 0.0
    if ax > _sqrt(1.7976931348623157e+308):
        z = _div(_div(df, ax), ax)
        a = df/2.0
        log_tail = a * (_log(df) - 2.0 * _log(ax)) - _log(a) - lbeta(a, 0.5) if z < 2.220446049250313e-16 else libeta(a, 0.5, z)
    else:
        x2 = x * x
        log_tail = libetac(0.5, df/2.0, _div(x2, df + x2)) if df > 2.0 * x2 else libeta(df/2.0, 0.5, _div(df, df + x2))
    log_tail -= 0.6931471805599453
    return log_tail if x < 0.0 else log1p(-_exp(log_tail))
def quantile_students_t_complement(c):
    return -quantile_students_t(c.dist, c.param)
class sample_size_func():
    def __init__(self, a, b, s, d):
        self.alpha = a
        self.beta = b
        self.ratio = _div(s * s, d * d)
    def __call__(self, df):
        if df <= 2.2250738585072014e-308:
            return 1.0
        t = students_t_distribution().init(df)
        qa = 0.0
        qb = 0.0
        try:
            qa = quantile_students_t_complement(complement(t, self.alpha))
        except _overflow_error:
            return 1.7976931348623157e+308
        try:
            qb = quantile_students_t_complement(complement(t, self.beta))
        except _overflow_error:
            return -1.7976931348623157e+308 if self.beta < 0.0 else 1.7976931348623157e+308
        qa += qb
        qa *= qa
        qa *= self.ratio
        qa -= df + 1.0
        return qa
def solve_for_degrees_of_freedom(f, hint, rising, function):
    tol = eps_tolerance(53)
    max_iter = [200]
    r = bracket_and_solve_root_4(_cp(f), hint, 2.0, rising, _cp(tol), (max_iter, 0))
    result = r[0] + (r[1] - r[0])/2.0
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to the degrees of freedom or the answer is infinite. Current best guess is %1%', result)
    return result
def calculate_hill_df_guess(difference_from_mean, alpha, beta, sd):
    n = normal_distribution().init(0.0, 1.0)
    za = quantile_normal_complement(complement(n, alpha))
    zb = quantile_normal_complement(complement(n, beta))
    v_norm = _pow(_div((za + zb) * sd, difference_from_mean), 2) - 1.0
    hint = v_norm + (za * za - za * zb + zb * zb + 1.0)/2.0
    return 1.0 if hint <= 0.0 else hint
def students_t_distribution_find_degrees_of_freedom(difference_from_mean, alpha, beta, sd, hint):
    function = 'boost::math::students_t_distribution<%1%>::find_degrees_of_freedom'
    error_result = [0.0]
    if 0 == int(check_probability(function, alpha, (error_result, 0))) and check_probability(function, beta, (error_result, 0)):
        return error_result[0]
    if hint <= 0.0:
        hint = calculate_hill_df_guess(difference_from_mean, alpha, beta, sd)
    f = sample_size_func(alpha, beta, sd, difference_from_mean)
    return solve_for_degrees_of_freedom(_cp(f), hint, False, function)
def mode_students_t(_a):
    return 0.0
def median_students_t(_a):
    return 0.0
def mean_students_t(dist):
    df = dist.degrees_of_freedom()
    if _isnan(df) or df <= 1.0:
        return _raise_domain_error('boost::math::mean(students_t_distribution<%1%> const&, %1%)', 'Mean is undefined for degrees of freedom < 1 but got %1%.', df)
    return 0.0
def variance_students_t(dist):
    df = dist.degrees_of_freedom()
    if _isnan(df) or df <= 2.0:
        return _raise_domain_error('boost::math::variance(students_t_distribution<%1%> const&, %1%)', 'variance is undefined for degrees of freedom <= 2, but got %1%.', df)
    if _isinf(df):
        return 1.0
    limit = 2.220446049250313e-16
    limit = _div(1.0, limit)
    if df > limit:
        return 1.0
    return _div(df, df - 2.0)
def skewness_students_t(dist):
    df = dist.degrees_of_freedom()
    if _isnan(df) or dist.degrees_of_freedom() <= 3.0:
        return _raise_domain_error('boost::math::skewness(students_t_distribution<%1%> const&, %1%)', 'Skewness is undefined for degrees of freedom <= 3, but got %1%.', dist.degrees_of_freedom())
    return 0.0
def kurtosis_students_t(dist):
    df = dist.degrees_of_freedom()
    if _isnan(df) or df <= 4.0:
        return _raise_domain_error('boost::math::kurtosis(students_t_distribution<%1%> const&, %1%)', 'Kurtosis is undefined for degrees of freedom <= 4, but got %1%.', df)
    if _isinf(df):
        return 3.0
    limit = 2.220446049250313e-16
    limit = _div(1.0, limit)
    if df > limit:
        return 3.0
    return _div(6.0, df - 4.0) + 3.0
def kurtosis_excess_students_t(dist):
    df = dist.degrees_of_freedom()
    if _isnan(df) or df <= 4.0:
        return _raise_domain_error('boost::math::kurtosis_excess(students_t_distribution<%1%> const&, %1%)', 'Kurtosis_excess is undefined for degrees of freedom <= 4, but got %1%.', df)
    if _isinf(df):
        return 0.0
    limit = 2.220446049250313e-16
    limit = _div(1.0, limit)
    if df > limit:
        return 0.0
    return _div(6.0, df - 4.0)

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_df_gt0_to_inf, check_probability, check_x_not_NaN
from ..distributions.detail.derived_accessors import logcdf_normal
from ..distributions.normal import cdf_normal, cdf_normal_2, normal_distribution, normal_distribution_2, pdf_normal, quantile_normal_complement
from ..special_functions.beta import beta_4, ibeta, ibetac, lbeta, libeta, libetac
from ..special_functions.detail.t_distribution_inv import fast_students_t_quantile
from ..special_functions.log1p import log1p
from ..tools.toms748_solve import bracket_and_solve_root_4, eps_tolerance
