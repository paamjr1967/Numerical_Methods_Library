"""hypergeometric

Copyright 2008 Gautam Sewani
Copyright 2008 John Maddock
Copyright 2021 Paul A. Bristow

Translated from boost/math/distributions/hypergeometric.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

function_7 = 'boost::math::hypergeometric_distribution<%1%>::hypergeometric_distribution'
_function_8 = None
def function_8():
    global _function_8
    if _function_8 is None:
        _function_8 = 'boost::math::pdf(const hypergeometric_distribution<%1%>&, const %1%&)'
    return _function_8
_function_9 = None
def function_9():
    global _function_9
    if _function_9 is None:
        _function_9 = 'boost::math::cdf(const hypergeometric_distribution<%1%>&, const %1%&)'
    return _function_9
class hypergeometric_distribution():
    def __init__(self):
        self.m_n = 0
        self.m_N = 0
        self.m_r = 0
    def init(self, r, n, N):
        self.m_n = n
        self.m_N = N
        self.m_r = r
        ret = [0.0]
        self.check_params(function_7, (ret, 0))
        return self
    def total(self):
        return self.m_N
    def defective(self):
        return self.m_r
    def sample_count(self):
        return self.m_n
    def check_params(self, function, result):
        if self.m_r > self.m_N:
            result[0][result[1]] = _raise_domain_error(function, 'Parameter r out of range: must be <= N but got %1%', float(self.m_r))
            return False
        if self.m_n > self.m_N:
            result[0][result[1]] = _raise_domain_error(function, 'Parameter n out of range: must be <= N but got %1%', float(self.m_n))
            return False
        return True
    def check_x(self, x, function, result):
        if x < max(0, _s64(self.m_n + self.m_r) - _s64(self.m_N)) & 0xffffffffffffffff:
            result[0][result[1]] = _raise_domain_error(function, 'Random variable out of range: must be > 0 and > m + r - N but got %1%', float(x))
            return False
        if x > min(self.m_r, self.m_n):
            result[0][result[1]] = _raise_domain_error(function, 'Random variable out of range: must be less than both n and r but got %1%', float(x))
            return False
        return True
def range__hypergeometric(dist):
    r = dist.defective()
    n = dist.sample_count()
    N = dist.total()
    l = max(0, _s64(n + r) - _s64(N)) & 0xffffffffffffffff
    u = min(r, n)
    return [l, u]
def support_hypergeometric(d):
    return range__hypergeometric(d)
def pdf_hypergeometric(dist, x):
    result = [0.0]
    if not dist.check_params(function_8(), (result, 0)):
        return result[0]
    if not dist.check_x(x, function_8(), (result, 0)):
        return result[0]
    return hypergeometric_pdf(x, dist.defective(), dist.sample_count(), dist.total())
def pdf_hypergeometric_2(dist, x):
    r = x
    u = lltrunc(r) & 0xffffffffffffffff
    if float(u) == r:
        return pdf_hypergeometric(dist, u)
    result = [0.0]
    if not dist.check_params(function_8(), (result, 0)):
        return result[0]
    lower = float(max(0, _s64(dist.sample_count() + dist.defective()) - _s64(dist.total())))
    upper = float(min(dist.defective(), dist.sample_count()))
    if (not _isfinite(r) or not (r > lower)) or not (r < upper):
        return _raise_domain_error(function_8(), 'Random variable out of range: must be between max(0, n + r - N) and min(n, r) but got %1%', r)
    return hypergeometric_pdf_noninteger(r, u, dist.defective(), dist.sample_count(), dist.total())
def cdf_hypergeometric(dist, x):
    result = [0.0]
    if not dist.check_params(function_9(), (result, 0)):
        return result[0]
    if not dist.check_x(x, function_9(), (result, 0)):
        return result[0]
    return hypergeometric_cdf(x, dist.defective(), dist.sample_count(), dist.total(), False)
def cdf_hypergeometric_2(dist, x):
    r = x
    u = lltrunc(r) & 0xffffffffffffffff
    if float(u) != r:
        return _raise_domain_error(function_9(), 'Random variable out of range: must be an integer but got %1%', r)
    return cdf_hypergeometric(dist, u)
def cdf_hypergeometric_complement(c):
    result = [0.0]
    if not c.dist.check_params(function_9(), (result, 0)):
        return result[0]
    if not c.dist.check_x(c.param, function_9(), (result, 0)):
        return result[0]
    return hypergeometric_cdf(c.param, c.dist.defective(), c.dist.sample_count(), c.dist.total(), True)
def cdf_hypergeometric_complement_2(c):
    r = c.param
    u = lltrunc(r) & 0xffffffffffffffff
    if float(u) != r:
        return _raise_domain_error(function_9(), 'Random variable out of range: must be an integer but got %1%', r)
    return cdf_hypergeometric_complement(complement(c.dist, u))
def hypergeometric_round_quantile(d, s, p, c):
    return round_discrete_quantile_hypergeometric(d, float(s.up), p, c) if s.ambiguous else float(s.up)
def quantile_hypergeometric(dist, p):
    result = [0.0]
    function = 'boost::math::quantile(const hypergeometric_distribution<%1%>&, %1%)'
    if 0 == int(dist.check_params(function, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, p, (result, 0))):
        return result[0]
    if p == 0.0:
        return float(support_hypergeometric(dist)[0])
    if p == 1.0:
        return float(support_hypergeometric(dist)[1])
    return hypergeometric_round_quantile(dist, hypergeometric_quantile(p, 1.0 - p, False, dist.defective(), dist.sample_count(), dist.total()), p, False)
def quantile_hypergeometric_complement(c):
    result = [0.0]
    function = 'quantile(const complemented2_type<hypergeometric_distribution<%1%>, %1%>&)'
    if 0 == int(c.dist.check_params(function, (result, 0))):
        return result[0]
    if 0 == int(check_probability(function, c.param, (result, 0))):
        return result[0]
    if c.param == 1.0:
        return float(support_hypergeometric(c.dist)[0])
    if c.param == 0.0:
        return float(support_hypergeometric(c.dist)[1])
    return hypergeometric_round_quantile(c.dist, hypergeometric_quantile(1.0 - c.param, c.param, True, c.dist.defective(), c.dist.sample_count(), c.dist.total()), c.param, True)
def mean_hypergeometric(dist):
    return _div(float(dist.defective() * dist.sample_count()), float(dist.total()))
def variance_hypergeometric(dist):
    r = float(dist.defective())
    n = float(dist.sample_count())
    N = float(dist.total())
    return _div(n * r * (N - r) * (N - n), N * N * (N - 1.0))
def mode_hypergeometric(dist):
    r = float(dist.defective())
    n = float(dist.sample_count())
    N = float(dist.total())
    return _floor(_div((r + 1.0) * (n + 1.0), N + 2.0))
def skewness_hypergeometric(dist):
    r = float(dist.defective())
    n = float(dist.sample_count())
    N = float(dist.total())
    return _div((N - 2.0 * r) * _sqrt(N - 1.0) * (N - 2.0 * n), _sqrt(n * r * (N - r) * (N - n)) * (N - 2.0))
def kurtosis_excess_hypergeometric(dist):
    m = float(dist.defective())
    n = float(dist.sample_count())
    n2 = n * n
    N = float(dist.total())
    N2 = N * N
    result = _div((N - 1.0) * N2 * (_div(3.0 * m * (N - m) * (n2 * -N + (n - 2.0) * N2 + 6.0 * n * (N - n)), N2) - 6.0 * n * (N - n) + N * (N + 1.0)), m * n * (N - 3.0) * (N - 2.0) * (N - m) * (N - n))
    return result
def kurtosis_hypergeometric(dist):
    return kurtosis_excess_hypergeometric(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_probability
from ..distributions.detail.hypergeometric_cdf import hypergeometric_cdf
from ..distributions.detail.hypergeometric_pdf import hypergeometric_pdf, hypergeometric_pdf_noninteger
from ..distributions.detail.hypergeometric_quantile import hypergeometric_quantile
from ..distributions.detail.inv_discrete_quantile import round_discrete_quantile_hypergeometric
from ..special_functions.trunc import lltrunc
