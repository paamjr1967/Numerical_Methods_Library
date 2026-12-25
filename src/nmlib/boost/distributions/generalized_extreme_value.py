"""generalized_extreme_value

Copyright Nick Thompson 2026.

Translated from boost/math/distributions/generalized_extreme_value.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf

class generalized_extreme_value_distribution():
    def __init__(self):
        self.m_location = 0.0
        self.m_scale = 0.0
        self.m_shape = 0.0
    def init(self, location, scale, shape):
        self.m_location = location
        self.m_scale = scale
        self.m_shape = shape
        function = 'boost::math::generalized_extreme_value_distribution<%1%>::generalized_extreme_value_distribution'
        result = [0.0]
        check_location(function, location, (result, 0))
        check_scale(function, scale, (result, 0))
        check_finite(function, shape, (result, 0))
        return self
    def location(self):
        return self.m_location
    def scale(self):
        return self.m_scale
    def shape(self):
        return self.m_shape
def check_gev(function, dist, result):
    return (check_location(function, dist.location(), result) and check_scale(function, dist.scale(), result)) and check_finite(function, dist.shape(), result)
def gev_log_t(x, mu, sigma, xi, L):
    z = _div(x - mu, sigma)
    if xi == 0.0:
        L[0][L[1]] = z
        return 1
    endpoint = mu - _div(sigma, xi)
    if x == endpoint:
        return 2
    if int(xi > 0.0) == int(x < endpoint):
        return 0 if xi > 0.0 else 3
    s = xi * z
    if s <= -1.0:
        return 2
    L[0][L[1]] = z * (1.0 - s/2.0) if abs(s) < 2.220446049250313e-16 else _div(log1p_2(s), xi)
    return 1
def gev_standard_quantile(y, log_y, xi):
    a = -xi * log_y
    if xi == 0.0 or abs(a) < 2.220446049250313e-16:
        return -log_y * (1.0 + a/2.0)
    if abs(a) > 1.0:
        return _div(_pow(y, -xi) - 1.0, xi)
    return _div(expm1(a), xi)
def gev_expm1mx(x):
    if abs(x) > 0.5:
        return expm1(x) - x
    term = (x * x)/2.0
    sum_ = term
    n = 3
    while abs(term) > 2.220446049250313e-16 * abs(sum_):
        term *= _div(x, float(n))
        sum_ += term
        n += 1
    return sum_
def gev_log_moment_combination(c, xi):
    k_max = 4 if c[2] != 0 else (3 if c[1] != 0 else 2)
    if float(k_max) * abs(xi) > 0.75:
        l1 = lgamma_4(1.0 - xi)
        sum_ = 0.0
        for k in range(2, 5):
            if c[k - 2] != 0:
                sum_ += float(c[k - 2]) * (lgamma_4(1.0 - float(k) * xi) - float(k) * l1)
        return sum_
    power = [2.0, 3.0, 4.0]
    xi_j = xi
    sum_2 = 0.0
    max_terms = 1000000
    j = 2
    while True:
        weight = 0.0
        for k2 in range(2, 5):
            power[k2 - 2] *= float(k2)
            weight += float(c[k2 - 2]) * (power[k2 - 2] - float(k2))
        xi_j *= xi
        term = _div(zeta(float(j)), float(j)) * weight * xi_j
        sum_2 += term
        if weight != 0.0 and abs(term) <= 2.220446049250313e-16 * abs(sum_2):
            return sum_2
        if j > 1000000:
            return _raise_evaluation_error('boost::math::generalized_extreme_value moments', 'Series did not converge for shape %1%.', xi)
        j += 1
def gev_is_gumbel(xi):
    return abs(xi) < 2.220446049250313e-16
def gev_infinity():
    return _inf
def gev_undefined_moment(function, message, xi):
    return _raise_domain_error(function, message, xi)
def support_generalized_extreme_value(dist):
    xi = dist.shape()
    endpoint = 0.0 if xi == 0.0 else dist.location() - _div(dist.scale(), xi)
    if xi > 0.0:
        return [endpoint, 1.7976931348623157e+308]
    if xi < 0.0:
        return [-1.7976931348623157e+308, endpoint]
    return [-1.7976931348623157e+308, 1.7976931348623157e+308]
def logpdf_generalized_extreme_value(dist, x):
    function = 'boost::math::logpdf(const generalized_extreme_value_distribution<%1%>&, %1%)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)) or not check_x_not_NaN(function, x, (result, 0)):
        return result[0]
    xi = dist.shape()
    if _isinf(x):
        return -_inf
    L = [0.0]
    _t1 = gev_log_t(x, dist.location(), dist.scale(), xi, (L, 0))
    if _t1 == 1:
        pass
    elif _t1 == 2:
        if xi == -1.0:
            return -_log(dist.scale())
        if xi < -1.0:
            return _raise_overflow_error(function, None)
        return -_inf
    else:
        return -_inf
    t = _exp(-L[0])
    if _isinf(t):
        return -_inf
    return -_log(dist.scale()) - (1.0 + xi) * L[0] - t
def pdf_generalized_extreme_value(dist, x):
    function = 'boost::math::pdf(const generalized_extreme_value_distribution<%1%>&, %1%)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)) or not check_x_not_NaN(function, x, (result, 0)):
        return result[0]
    xi = dist.shape()
    if _isinf(x):
        return 0.0
    L = [0.0]
    _t1 = gev_log_t(x, dist.location(), dist.scale(), xi, (L, 0))
    if _t1 == 1:
        pass
    elif _t1 == 2:
        if xi == -1.0:
            return _div(1.0, dist.scale())
        if xi < -1.0:
            return _raise_overflow_error(function, None)
        return 0.0
    else:
        return 0.0
    t = _exp(-L[0])
    if _isinf(t):
        return 0.0
    return _div(_exp(-(1.0 + xi) * L[0] - t), dist.scale())
def gev_cdf_imp(dist, x, complement, take_log, function):
    result = [0.0]
    if not check_gev(function, dist, (result, 0)) or not check_x_not_NaN(function, x, (result, 0)):
        return result[0]
    zero = -_inf if take_log else 0.0
    one = 0.0 if take_log else 1.0
    if _isinf(x):
        return zero if int(x < 0.0) != int(complement) else one
    xi = dist.shape()
    L = [0.0]
    _t1 = gev_log_t(x, dist.location(), dist.scale(), xi, (L, 0))
    if _t1 == 1:
        pass
    elif _t1 == 2:
        return zero if int(xi > 0.0) != int(complement) else one
    elif _t1 == 0:
        return one if complement else zero
    else:
        return zero if complement else one
    t = _exp(-L[0])
    if not complement:
        return -t if take_log else _exp(-t)
    q = -expm1(-t)
    if not take_log:
        return q
    if t < 2.220446049250313e-16:
        return -L[0] - t/2.0
    return _log(q) if t < 0.6931471805599453 else log1p(-_exp(-t))
def gev_quantile_imp(dist, p, complement, function):
    result = [0.0]
    if not check_gev(function, dist, (result, 0)) or not check_probability(function, p, (result, 0)):
        return result[0]
    xi = dist.shape()
    mu = dist.location()
    sigma = dist.scale()
    lower_end = p == 1.0 if complement else p == 0.0
    upper_end = p == 0.0 if complement else p == 1.0
    if lower_end:
        return mu - _div(sigma, xi) if xi > 0.0 else -_raise_overflow_error(function, None)
    if upper_end:
        return mu - _div(sigma, xi) if xi < 0.0 else _raise_overflow_error(function, None)
    y = -log1p(-p) if complement else -_log(p)
    return mu + sigma * gev_standard_quantile(y, _log(y), xi)
def cdf_generalized_extreme_value(dist, x):
    return gev_cdf_imp(dist, x, False, False, 'boost::math::cdf(const generalized_extreme_value_distribution<%1%>&, %1%)')
def cdf_generalized_extreme_value_complement(c):
    return gev_cdf_imp(c.dist, c.param, True, False, 'boost::math::cdf(const generalized_extreme_value_distribution<%1%>&, %1%)')
def logcdf_generalized_extreme_value(dist, x):
    return gev_cdf_imp(dist, x, False, True, 'boost::math::logcdf(const generalized_extreme_value_distribution<%1%>&, %1%)')
def quantile_generalized_extreme_value(dist, p):
    return gev_quantile_imp(dist, p, False, 'boost::math::quantile(const generalized_extreme_value_distribution<%1%>&, %1%)')
def quantile_generalized_extreme_value_complement(c):
    return gev_quantile_imp(c.dist, c.param, True, 'boost::math::quantile(const generalized_extreme_value_distribution<%1%>&, %1%)')
def mean_generalized_extreme_value(dist):
    function = 'boost::math::mean(const generalized_extreme_value_distribution<%1%>&)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)):
        return result[0]
    xi = dist.shape()
    if xi >= 1.0:
        return gev_infinity()
    if gev_is_gumbel(xi):
        return mean_extreme_value(extreme_value_distribution().init(dist.location(), dist.scale()))
    return dist.location() + _div(dist.scale() * tgamma1pm1(-xi), xi)
def variance_generalized_extreme_value(dist):
    function = 'boost::math::variance(const generalized_extreme_value_distribution<%1%>&)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)):
        return result[0]
    xi = dist.shape()
    if 2.0 * xi >= 1.0:
        return gev_infinity()
    sigma = dist.scale()
    if gev_is_gumbel(xi):
        return (sigma * sigma * 9.869604401089358)/6.0
    a2 = [1, 0, 0]
    g1 = tgamma_5(1.0 - xi)
    s = _div(sigma * g1, xi)
    return s * s * expm1(gev_log_moment_combination(a2, xi))
def standard_deviation_generalized_extreme_value(dist):
    return _sqrt(variance_generalized_extreme_value(dist))
def skewness_generalized_extreme_value(dist):
    function = 'boost::math::skewness(const generalized_extreme_value_distribution<%1%>&)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)):
        return result[0]
    xi = dist.shape()
    if 3.0 * xi >= 1.0:
        return gev_undefined_moment(function, 'The skewness is undefined for shape >= 1/3, but got %1%.', xi)
    if gev_is_gumbel(xi):
        return skewness_extreme_value(extreme_value_distribution().init(0.0, 1.0))
    a2 = [1, 0, 0]
    a3 = [0, 1, 0]
    b = [-3, 1, 0]
    A2 = gev_log_moment_combination(a2, xi)
    A3 = gev_log_moment_combination(a3, xi)
    numerator = gev_log_moment_combination(b, xi) + gev_expm1mx(A3) - 3.0 * gev_expm1mx(A2)
    v = expm1(A2)
    skew = _div(numerator, v * _sqrt(v))
    return skew if xi > 0.0 else -skew
def kurtosis_excess_generalized_extreme_value(dist):
    function = 'boost::math::kurtosis_excess(const generalized_extreme_value_distribution<%1%>&)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)):
        return result[0]
    xi = dist.shape()
    if 4.0 * xi >= 1.0:
        return gev_undefined_moment(function, 'The kurtosis is undefined for shape >= 1/4, but got %1%.', xi)
    if gev_is_gumbel(xi):
        return kurtosis_excess_extreme_value(extreme_value_distribution().init(0.0, 1.0))
    a2 = [1, 0, 0]
    a3 = [0, 1, 0]
    a4 = [0, 0, 1]
    c = [6, -4, 1]
    A2 = gev_log_moment_combination(a2, xi)
    A3 = gev_log_moment_combination(a3, xi)
    A4 = gev_log_moment_combination(a4, xi)
    numerator = gev_log_moment_combination(c, xi) + gev_expm1mx(A4) - 4.0 * gev_expm1mx(A3) + 6.0 * gev_expm1mx(A2)
    v = expm1(A2)
    return _div(numerator, v * v) - 3.0
def kurtosis_generalized_extreme_value(dist):
    return kurtosis_excess_generalized_extreme_value(dist) + 3.0
def mode_generalized_extreme_value(dist):
    function = 'boost::math::mode(const generalized_extreme_value_distribution<%1%>&)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)):
        return result[0]
    xi = dist.shape()
    if xi <= -1.0:
        return dist.location() - _div(dist.scale(), xi)
    return dist.location() + dist.scale() * gev_standard_quantile(1.0 + xi, log1p(xi), xi)
def median_generalized_extreme_value(dist):
    function = 'boost::math::median(const generalized_extreme_value_distribution<%1%>&)'
    result = [0.0]
    if not check_gev(function, dist, (result, 0)):
        return result[0]
    return dist.location() + dist.scale() * gev_standard_quantile(0.6931471805599453, -0.36651292058166435, dist.shape())

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_finite, check_location, check_probability, check_scale, check_x_not_NaN
from ..distributions.extreme_value import extreme_value_distribution, kurtosis_excess_extreme_value, mean_extreme_value, skewness_extreme_value
from ..special_functions.expm1 import expm1
from ..special_functions.gamma import lgamma_4, tgamma1pm1, tgamma_5
from ..special_functions.log1p import log1p, log1p_2
from ..special_functions.zeta import zeta
