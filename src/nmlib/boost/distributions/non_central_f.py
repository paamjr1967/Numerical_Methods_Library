"""non_central_f

Copyright John Maddock 2008.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/non_central_f.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

class non_central_f_distribution():
    def __init__(self):
        self.v1 = 0.0
        self.v2 = 0.0
        self.ncp = 0.0
    def init(self, v1_, v2_, lambda_):
        self.v1 = v1_
        self.v2 = v2_
        self.ncp = lambda_
        function = 'boost::math::non_central_f_distribution<%1%>::non_central_f_distribution(%1%,%1%)'
        r = [0.0]
        check_df(function, self.v1, (r, 0))
        check_df(function, self.v2, (r, 0))
        check_non_centrality(function, lambda_, (r, 0))
        return self
    def degrees_of_freedom1(self):
        return self.v1
    def degrees_of_freedom2(self):
        return self.v2
    def non_centrality(self):
        return self.ncp
def support_non_central_f(_a):
    return [0.0, 1.7976931348623157e+308]
def mean_non_central_f(dist):
    function = 'mean(non_central_f_distribution<%1%> const&)'
    v1 = dist.degrees_of_freedom1()
    v2 = dist.degrees_of_freedom2()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, v1, (r, 0)) or not check_df(function, v2, (r, 0))) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    if v2 <= 2.0:
        return _raise_domain_error(function, 'Second degrees of freedom parameter was %1%, but must be > 2 !', v2)
    return _div(v2 * (v1 + l), v1 * (v2 - 2.0))
def mode_non_central_f(dist):
    function = 'mode(non_central_chi_squared_distribution<%1%> const&)'
    n = dist.degrees_of_freedom1()
    m = dist.degrees_of_freedom2()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, n, (r, 0)) or not check_df(function, m, (r, 0))) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    guess = _div(m * (n + l), n * (m - 2.0)) if m > 2.0 else 1.0
    return generic_find_mode_non_central_f(dist, guess, function, 0.0)
def variance_non_central_f(dist):
    function = 'variance(non_central_f_distribution<%1%> const&)'
    n = dist.degrees_of_freedom1()
    m = dist.degrees_of_freedom2()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, n, (r, 0)) or not check_df(function, m, (r, 0))) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    if m <= 4.0:
        return _raise_domain_error(function, 'Second degrees of freedom parameter was %1%, but must be > 4 !', m)
    result = 2.0 * m * m * ((n + l) * (n + l) + (m - 2.0) * (n + 2.0 * l))
    result = _div(result, (m - 4.0) * (m - 2.0) * (m - 2.0) * n * n)
    return result
def skewness_non_central_f(dist):
    function = 'skewness(non_central_f_distribution<%1%> const&)'
    n = dist.degrees_of_freedom1()
    m = dist.degrees_of_freedom2()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, n, (r, 0)) or not check_df(function, m, (r, 0))) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    if m <= 6.0:
        return _raise_domain_error(function, 'Second degrees of freedom parameter was %1%, but must be > 6 !', m)
    result = 2.8284271247461903
    result *= _sqrt(m - 4.0)
    result *= n * (m + n - 2.0) * (m + 2.0 * n - 2.0) + 3.0 * (m + n - 2.0) * (m + 2.0 * n - 2.0) * l + 6.0 * (m + n - 2.0) * l * l + 2.0 * l * l * l
    result = _div(result, (m - 6.0) * _pow(n * (m + n - 2.0) + 2.0 * (m + n - 2.0) * l + l * l, 1.5))
    return result
def kurtosis_excess_non_central_f(dist):
    function = 'kurtosis_excess(non_central_f_distribution<%1%> const&)'
    n = dist.degrees_of_freedom1()
    m = dist.degrees_of_freedom2()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, n, (r, 0)) or not check_df(function, m, (r, 0))) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    if m <= 8.0:
        return _raise_domain_error(function, 'Second degrees of freedom parameter was %1%, but must be > 8 !', m)
    l2 = l * l
    l3 = l2 * l
    l4 = l2 * l2
    result = _div(3.0 * (m - 4.0) * (n * (m + n - 2.0) * (4.0 * (m - 2.0) * (m - 2.0) + (m - 2.0) * (m + 10.0) * n + (10.0 + m) * n * n) + 4.0 * (m + n - 2.0) * (4.0 * (m - 2.0) * (m - 2.0) + (m - 2.0) * (10.0 + m) * n + (10.0 + m) * n * n) * l + 2.0 * (10.0 + m) * (m + n - 2.0) * (2.0 * m + 3.0 * n - 4.0) * l2 + 4.0 * (10.0 + m) * (-2.0 + m + n) * l3 + (10.0 + m) * l4), (-8.0 + m) * (-6.0 + m) * pow__23(n * (-2.0 + m + n) + 2.0 * (-2.0 + m + n) * l + l2))
    return result
def kurtosis_non_central_f(dist):
    return kurtosis_excess_non_central_f(dist) + 3.0
def pdf_non_central_f(dist, x):
    alpha = dist.degrees_of_freedom1()/2.0
    beta = dist.degrees_of_freedom2()/2.0
    y = _div(x * alpha, beta)
    r = pdf_non_central_beta_2(non_central_beta_distribution_2(alpha, beta, dist.non_centrality()), _div(y, 1.0 + y))
    return checked_narrowing_cast(_div(r * _div(dist.degrees_of_freedom1(), dist.degrees_of_freedom2()), (1.0 + y) * (1.0 + y)), 'pdf(non_central_f_distribution<%1%>, %1%)')
def cdf_non_central_f(dist, x):
    function = 'cdf(const non_central_f_distribution<%1%>&, %1%)'
    r = [0.0]
    if (not check_df(function, dist.degrees_of_freedom1(), (r, 0)) or not check_df(function, dist.degrees_of_freedom2(), (r, 0))) or not check_non_centrality(function, dist.non_centrality(), (r, 0)):
        return r[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function, 'Random Variable parameter was %1%, but must be > 0 !', x)
    alpha = dist.degrees_of_freedom1()/2.0
    beta = dist.degrees_of_freedom2()/2.0
    y = _div(x * alpha, beta)
    c = _div(y, 1.0 + y)
    cp = _div(1.0, 1.0 + y)
    r[0] = non_central_beta_cdf(c, cp, alpha, beta, dist.non_centrality(), False)
    return r[0]
def cdf_non_central_f_complement(c):
    function = 'cdf(complement(const non_central_f_distribution<%1%>&, %1%))'
    r = [0.0]
    if (not check_df(function, c.dist.degrees_of_freedom1(), (r, 0)) or not check_df(function, c.dist.degrees_of_freedom2(), (r, 0))) or not check_non_centrality(function, c.dist.non_centrality(), (r, 0)):
        return r[0]
    if c.param < 0.0 or not _isfinite(c.param):
        return _raise_domain_error(function, 'Random Variable parameter was %1%, but must be > 0 !', c.param)
    alpha = c.dist.degrees_of_freedom1()/2.0
    beta = c.dist.degrees_of_freedom2()/2.0
    y = _div(c.param * alpha, beta)
    x = _div(y, 1.0 + y)
    cx = _div(1.0, 1.0 + y)
    r[0] = non_central_beta_cdf(x, cx, alpha, beta, c.dist.non_centrality(), True)
    return r[0]
def quantile_non_central_f(dist, p):
    alpha = dist.degrees_of_freedom1()/2.0
    beta = dist.degrees_of_freedom2()/2.0
    x = quantile_non_central_beta(non_central_beta_distribution().init(alpha, beta, dist.non_centrality()), p)
    if x == 1.0:
        return _raise_overflow_error('quantile(const non_central_f_distribution<%1%>&, %1%)', 'Result of non central F quantile is too large to represent.')
    return _div(x, 1.0 - x) * _div(dist.degrees_of_freedom2(), dist.degrees_of_freedom1())
def quantile_non_central_f_complement(c):
    alpha = c.dist.degrees_of_freedom1()/2.0
    beta = c.dist.degrees_of_freedom2()/2.0
    x = quantile_non_central_beta_complement(complement(non_central_beta_distribution().init(alpha, beta, c.dist.non_centrality()), c.param))
    if x == 1.0:
        return _raise_overflow_error('quantile(complement(const non_central_f_distribution<%1%>&, %1%))', 'Result of non central F quantile is too large to represent.')
    return _div(x, 1.0 - x) * _div(c.dist.degrees_of_freedom2(), c.dist.degrees_of_freedom1())

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_df, check_non_centrality
from ..distributions.detail.generic_mode import generic_find_mode_non_central_f
from ..distributions.non_central_beta import non_central_beta_cdf, non_central_beta_distribution, non_central_beta_distribution_2, pdf_non_central_beta_2, quantile_non_central_beta, quantile_non_central_beta_complement
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.pow import pow__23
