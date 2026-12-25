"""fisher_f

Copyright John Maddock 2006.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/fisher_f.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

class fisher_f_distribution():
    def __init__(self):
        self.m_df1 = 0.0
        self.m_df2 = 0.0
    def init(self, i, j):
        self.m_df1 = i
        self.m_df2 = j
        function = 'fisher_f_distribution<%1%>::fisher_f_distribution'
        result = [0.0]
        check_df(function, self.m_df1, (result, 0))
        check_df(function, self.m_df2, (result, 0))
        return self
    def degrees_of_freedom1(self):
        return self.m_df1
    def degrees_of_freedom2(self):
        return self.m_df2
def support_fisher_f(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_fisher_f(dist, x):
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    function = 'boost::math::pdf(fisher_f_distribution<%1%> const&, %1%)'
    if 0 == int(check_df(function, df1, (error_result, 0)) and check_df(function, df2, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'Random variable parameter was %1%, but must be > 0 !', x)
    if x == 0.0:
        if df1 < 2.0:
            return _raise_overflow_error(function, None)
        if df1 == 2.0:
            return 1.0
        return 0.0
    v1x = df1 * x
    result = 0.0
    if v1x > df2:
        result = _div(df2 * df1, (df2 + v1x) * (df2 + v1x))
        result *= ibeta_derivative(df2/2.0, df1/2.0, _div(df2, df2 + v1x))
    else:
        result = df2 + df1 * x
        result = _div(result * df1 - x * df1 * df1, result * result)
        result *= ibeta_derivative(df1/2.0, df2/2.0, _div(v1x, df2 + v1x))
    return result
def cdf_fisher_f(dist, x):
    function = 'boost::math::cdf(fisher_f_distribution<%1%> const&, %1%)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'Random Variable parameter was %1%, but must be > 0 !', x)
    v1x = df1 * x
    return ibetac(df2/2.0, df1/2.0, _div(df2, df2 + v1x)) if v1x > df2 else ibeta(df1/2.0, df2/2.0, _div(v1x, df2 + v1x))
def quantile_fisher_f(dist, p):
    function = 'boost::math::quantile(fisher_f_distribution<%1%> const&, %1%)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int((check_df(function, df1, (error_result, 0)) and check_df(function, df2, (error_result, 0))) and check_probability(function, p, (error_result, 0))):
        return error_result[0]
    x = 0.0
    y = [0.0]
    x = ibeta_inv(df1/2.0, df2/2.0, p, (y, 0))
    return _div(df2 * x, df1 * y[0])
def cdf_fisher_f_complement(c):
    function = 'boost::math::cdf(fisher_f_distribution<%1%> const&, %1%)'
    df1 = c.dist.degrees_of_freedom1()
    df2 = c.dist.degrees_of_freedom2()
    x = c.param
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'Random Variable parameter was %1%, but must be > 0 !', x)
    v1x = df1 * x
    return ibeta(df2/2.0, df1/2.0, _div(df2, df2 + v1x)) if v1x > df2 else ibetac(df1/2.0, df2/2.0, _div(v1x, df2 + v1x))
def logcdf_fisher_f(dist, x):
    function = 'boost::math::logcdf(fisher_f_distribution<%1%> const&, %1%)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0)) and check_df(function, df2, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'Random Variable parameter was %1%, but must be > 0 !', x)
    v1x = df1 * x
    return libetac(df2/2.0, df1/2.0, _div(df2, df2 + v1x)) if v1x > df2 else libeta(df1/2.0, df2/2.0, _div(v1x, df2 + v1x))
def quantile_fisher_f_complement(c):
    function = 'boost::math::quantile(fisher_f_distribution<%1%> const&, %1%)'
    df1 = c.dist.degrees_of_freedom1()
    df2 = c.dist.degrees_of_freedom2()
    p = c.param
    error_result = [0.0]
    if 0 == int((check_df(function, df1, (error_result, 0)) and check_df(function, df2, (error_result, 0))) and check_probability(function, p, (error_result, 0))):
        return error_result[0]
    x = 0.0
    y = [0.0]
    x = ibetac_inv(df1/2.0, df2/2.0, p, (y, 0))
    return _div(df2 * x, df1 * y[0])
def mean_fisher_f(dist):
    function = 'boost::math::mean(fisher_f_distribution<%1%> const&)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if df2 <= 2.0:
        return _raise_domain_error(function, 'Second degree of freedom was %1% but must be > 2 in order for the distribution to have a mean.', df2)
    return _div(df2, df2 - 2.0)
def variance_fisher_f(dist):
    function = 'boost::math::variance(fisher_f_distribution<%1%> const&)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if df2 <= 4.0:
        return _raise_domain_error(function, 'Second degree of freedom was %1% but must be > 4 in order for the distribution to have a valid variance.', df2)
    return _div(2.0 * df2 * df2 * (df1 + df2 - 2.0), df1 * (df2 - 2.0) * (df2 - 2.0) * (df2 - 4.0))
def mode_fisher_f(dist):
    function = 'boost::math::mode(fisher_f_distribution<%1%> const&)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if df1 <= 2.0:
        return _raise_domain_error(function, 'First degree of freedom was %1% but must be > 2 in order for the distribution to have a mode.', df1)
    return _div(df2 * (df1 - 2.0), df1 * (df2 + 2.0))
def skewness_fisher_f(dist):
    function = 'boost::math::skewness(fisher_f_distribution<%1%> const&)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if df2 <= 6.0:
        return _raise_domain_error(function, 'Second degree of freedom was %1% but must be > 6 in order for the distribution to have a skewness.', df2)
    return _div(2.0 * (df2 + 2.0 * df1 - 2.0) * _sqrt(_div(2.0 * df2 - 8.0, df1 * (df2 + df1 - 2.0))), df2 - 6.0)
def kurtosis_fisher_f(dist):
    return 3.0 + kurtosis_excess_fisher_f(dist)
def kurtosis_excess_fisher_f(dist):
    function = 'boost::math::kurtosis_excess(fisher_f_distribution<%1%> const&)'
    df1 = dist.degrees_of_freedom1()
    df2 = dist.degrees_of_freedom2()
    error_result = [0.0]
    if 0 == int(check_df(function, df1, (error_result, 0))) and check_df(function, df2, (error_result, 0)):
        return error_result[0]
    if df2 <= 8.0:
        return _raise_domain_error(function, 'Second degree of freedom was %1% but must be > 8 in order for the distribution to have a kurtosis.', df2)
    df2_2 = df2 * df2
    df1_2 = df1 * df1
    n = -16.0 + 20.0 * df2 - 8.0 * df2_2 + df2_2 * df2 + 44.0 * df1 - 32.0 * df2 * df1 + 5.0 * df2_2 * df1 - 22.0 * df1_2 + 5.0 * df2 * df1_2
    n *= 12.0
    d = df1 * (df2 - 6.0) * (df2 - 8.0) * (df1 + df2 - 2.0)
    return _div(n, d)

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_df, check_probability
from ..special_functions.beta import ibeta, ibeta_derivative, ibetac, libeta, libetac
from ..special_functions.detail.ibeta_inverse import ibeta_inv, ibetac_inv
