"""kolmogorov_smirnov

Copyright Evan Miller 2020

Translated from boost/math/distributions/kolmogorov_smirnov.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_10 = None
def function_10():
    global _function_10
    if _function_10 is None:
        _function_10 = 'boost::math::pdf(const kolmogorov_smirnov_distribution<%1%>&, %1%)'
    return _function_10
_function_11 = None
def function_11():
    global _function_11
    if _function_11 is None:
        _function_11 = 'boost::math::cdf(const kolmogorov_smirnov_distribution<%1%>&, %1%)'
    return _function_11
_function_12 = None
def function_12():
    global _function_12
    if _function_12 is None:
        _function_12 = 'boost::math::cdf(const complemented2_type<const kolmogorov_smirnov_distribution<%1%>&, %1%>)'
    return _function_12
_function_13 = None
def function_13():
    global _function_13
    if _function_13 is None:
        _function_13 = 'boost::math::quantile(const kolmogorov_smirnov_distribution<%1%>&, %1%)'
    return _function_13
_function_14 = None
def function_14():
    global _function_14
    if _function_14 is None:
        _function_14 = 'boost::math::quantile(const complemented2_type<const kolmogorov_smirnov_distribution<%1%>&, %1%>)'
    return _function_14
_function_15 = None
def function_15():
    global _function_15
    if _function_15 is None:
        _function_15 = 'boost::math::mean(const kolmogorov_smirnov_distribution<%1%>&)'
    return _function_15
_function_16 = None
def function_16():
    global _function_16
    if _function_16 is None:
        _function_16 = 'boost::math::median(const kolmogorov_smirnov_distribution<%1%>&)'
    return _function_16
_function_17 = None
def function_17():
    global _function_17
    if _function_17 is None:
        _function_17 = 'boost::math::mode(const kolmogorov_smirnov_distribution<%1%>&)'
    return _function_17
_function_18 = None
def function_18():
    global _function_18
    if _function_18 is None:
        _function_18 = 'boost::math::variance(const kolmogorov_smirnov_distribution<%1%>&)'
    return _function_18
_function_19 = None
def function_19():
    global _function_19
    if _function_19 is None:
        _function_19 = 'boost::math::skewness(const kolmogorov_smirnov_distribution<%1%>&)'
    return _function_19
_function_20 = None
def function_20():
    global _function_20
    if _function_20 is None:
        _function_20 = 'boost::math::kurtosis_excess(const kolmogorov_smirnov_distribution<%1%>&)'
    return _function_20
def kolmogorov_smirnov_use_constants():
    return True
def kolmogorov_smirnov_mode_constant():
    return 0.735467907916572
def kolmogorov_smirnov_median_constant():
    return 0.8275735551899077
def kolmogorov_smirnov_skewness_constant():
    return 0.8604261371436682
def kolmogorov_smirnov_kurtosis_excess_constant():
    return 0.8816189679105236
def kolmogorov_smirnov_x2n_error(x, n, u):
    product = two_product().init()
    x2 = x * x
    e1 = product.error(x, x, x2)
    e2 = product.error(x2, n, u)
    return e2 + e1 * n
def kolmogorov_smirnov_nome(x, n):
    u = x * x * n
    q = _exp(-2.0 * u)
    if q == 0.0:
        return q
    err = kolmogorov_smirnov_x2n_error(x, n, u)
    return q * (1.0 - 2.0 * err)
def kolmogorov_smirnov_pi_sqr_div_eight(lo):
    lo[0][lo[1]] = _ldexp(5108270.0, -47) + _ldexp(15913558.0, -71) + _ldexp(14839001.0, -95) + _ldexp(8424474.0, -119)
    return _ldexp(10349030.0, -23)
def kolmogorov_smirnov_pdf_small_x(x, n):
    eps = 2.220446049250313e-16
    pi2 = 9.869604401089358
    u = x * x * n
    if u == 0.0:
        return 0.0
    c_lo = [0.0]
    c_hi = kolmogorov_smirnov_pi_sqr_div_eight((c_lo, 0))
    W = _div(c_hi + c_lo[0], u)
    r = _exp(-W)
    half = 0.0
    if r < 2.2250738585072014e-308:
        half = _exp((-W)/2.0)
        if half == 0.0:
            return 0.0
    err = kolmogorov_smirnov_x2n_error(x, n, u)
    Wu = [0.0]
    eWu = [0.0]
    two_product().init()(W, u, (Wu, 0), (eWu, 0))
    delta = _div(c_hi - Wu[0] - eWu[0] + c_lo[0] - W * err, u)
    if half != 0.0:
        leading = _div(half * (1.0 - delta/2.0) * _sqrt(2.5066282746310007 * _sqrt(n) * (pi2/4.0 - u)), u)
        return leading * leading
    r *= 1.0 - delta
    r8 = r * r
    r8 *= r8
    r8 *= r8
    sum_ = 0.0
    term = 0.0
    pw = r
    mult = r8
    i = 0
    while True:
        term = pw * ((float(i) + 0.5) * (float(i) + 0.5) * pi2 - u)
        sum_ += term
        pw *= mult
        mult *= r8
        i += 1
        if not term > eps * sum_: break
    return _div(sum_ * 2.5066282746310007 * _sqrt(n), u * u)
def kolmogorov_smirnov_pdf_large_x(x, n):
    eps = 2.220446049250313e-16
    u = x * x * n
    r = _exp(-2.0 * u)
    if r < 2.2250738585072014e-308:
        half = _exp(-u)
        if half == 0.0:
            return 0.0
        err = kolmogorov_smirnov_x2n_error(x, n, u)
        leading = half * (1.0 - err) * _sqrt(8.0 * x * n)
        return leading * leading
    err2 = kolmogorov_smirnov_x2n_error(x, n, u)
    r *= 1.0 - 2.0 * err2
    r2 = r * r
    sum_ = 0.0
    term = 0.0
    pw = r
    odd = r2 * r
    i = 1
    while True:
        term = float(i) * float(i) * pw
        if _imod(i, 2) == 0:
            sum_ -= term
        else:
            sum_ += term
        pw *= odd
        odd *= r2
        i += 1
        if not term > eps * sum_: break
    return 8.0 * x * n * sum_
class kolmogorov_smirnov_distribution():
    def __init__(self):
        self.n_obs_ = 0.0
    def init(self, n):
        self.n_obs_ = n
        result = [0.0]
        check_df('boost::math::kolmogorov_smirnov_distribution<%1%>::kolmogorov_smirnov_distribution', self.n_obs_, (result, 0))
        return self
    def number_of_observations(self):
        return self.n_obs_
def kolmogorov_smirnov_lower_guess(p):
    L = 0.8139294181951905 - _log(p)
    W = L + _log(L)/2.0 if L > 1.0 else 1.0
    for i in range(3):
        e = _exp(-8.0 * W)
        h = W - _log(W)/2.0 - log1p_2(e) - L
        dh = 1.0 - _div(1.0, 2.0 * W) + _div(8.0 * e, 1.0 + e)
        W -= _div(h, dh)
    return W
def kolmogorov_smirnov_upper_guess(q):
    t0 = q/2.0
    a = t0 * t0 * t0
    b = a * a * t0 * t0
    c = b * a * a * t0
    r = 1.0
    for i in range(3):
        r3 = r * r * r
        r8 = r3 * r3 * r * r
        r15 = r8 * r3 * r3 * r
        phi = r - 1.0 - a * r3 * r + b * r8 * r - c * r15 * r
        dphi = 1.0 - 4.0 * a * r3 + 9.0 * b * r8 - 16.0 * c * r15
        r -= _div(phi, dphi)
    return (-(_log(q) - 0.6931471805599453 + log1p_2(r - 1.0)))/2.0
class kolmogorov_smirnov_lower_quantile_functor():
    _shared = ('distribution',)
    def __init__(self, dist, p):
        self.distribution = dist
        self.scale = _div(9.869604401089358, 8.0 * dist.number_of_observations())
        self.log_prob = 0.0
        self.log_prob = _log(p)
    def __call__(self, W):
        x = _sqrt(_div(self.scale, W))
        F = cdf_kolmogorov_smirnov(self.distribution, x)
        f = pdf_kolmogorov_smirnov(self.distribution, x)
        return [_log(F) - self.log_prob, _div(-f * x, 2.0 * W * F)]
class kolmogorov_smirnov_upper_quantile_functor():
    _shared = ('distribution',)
    def __init__(self, dist, q):
        self.distribution = dist
        self.n = dist.number_of_observations()
        self.log_prob = 0.0
        self.log_prob = _log(q)
    def __call__(self, V):
        x = _sqrt(_div(V, self.n))
        Q = cdf_kolmogorov_smirnov_complement(complement(self.distribution, x))
        f = pdf_kolmogorov_smirnov(self.distribution, x)
        return [_log(Q) - self.log_prob, _div(-f * x, 2.0 * V * Q)]
def kolmogorov_smirnov_quantile_imp(dist, p, q, function):
    n = dist.number_of_observations()
    if p == 0.0:
        return 0.0
    if q == 0.0:
        return _raise_overflow_error(function, None)
    digits = 51
    max_root_iterations = 200
    max_iter = [200]
    result = 0.0
    if p < 0.6:
        W = kolmogorov_smirnov_lower_guess(p)
        if p >= 2.2250738585072014e-305:
            W = newton_raphson_iterate_4(kolmogorov_smirnov_lower_quantile_functor(dist, p), W, 0.0, 1.7976931348623157e+308, 51, (max_iter, 0))
        else:
            max_iter[0] = 0
        result = _sqrt(_div(9.869604401089358, 8.0 * n * W))
    else:
        V = kolmogorov_smirnov_upper_guess(q)
        if q >= 2.2250738585072014e-305:
            V = newton_raphson_iterate_5(kolmogorov_smirnov_upper_quantile_functor(dist, q), V, 0.0, 1.7976931348623157e+308, 51, (max_iter, 0))
        else:
            max_iter[0] = 0
        result = _sqrt(_div(V, n))
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result)
    return result
def support_kolmogorov_smirnov(_a):
    return [0.0, 1.7976931348623157e+308]
def pdf_kolmogorov_smirnov(dist, x):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_x_not_NaN(function_10(), x, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_df(function_10(), n, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function_10(), 'Kolmogorov-Smirnov parameter was %1%, but must be > 0 !', x)
    if 2.0 * x * x * n < 3.141592653589793:
        return kolmogorov_smirnov_pdf_small_x(x, n)
    return kolmogorov_smirnov_pdf_large_x(x, n)
def cdf_kolmogorov_smirnov(dist, x):
    error_result = [0.0]
    n = dist.number_of_observations()
    if 0 == int(check_x_not_NaN(function_11(), x, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_df(function_11(), n, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function_11(), 'Random variable parameter was %1%, but must be between > 0 !', x)
    if x * x * n == 0.0:
        return 0.0
    if 2.0 * x * x * n > 3.141592653589793:
        q = kolmogorov_smirnov_nome(x, n)
        if q == 0.0:
            return 1.0
        return 1.0 + jacobi_theta4m1(0.0, q)
    return jacobi_theta4tau(0.0, (2.0 * x * x * n)/3.141592653589793)
def cdf_kolmogorov_smirnov_complement(c):
    x = c.param
    error_result = [0.0]
    dist = c.dist
    n = dist.number_of_observations()
    if 0 == int(check_x_not_NaN(function_12(), x, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_df(function_12(), n, (error_result, 0))):
        return error_result[0]
    if x < 0.0 or not _isfinite(x):
        return _raise_domain_error(function_12(), 'Random variable parameter was %1%, but must be between > 0 !', x)
    if x * x * n == 0.0:
        return 1.0
    if 2.0 * x * x * n > 3.141592653589793:
        q = kolmogorov_smirnov_nome(x, n)
        if q == 0.0:
            return 0.0
        return -jacobi_theta4m1(0.0, q)
    return 1.0 - jacobi_theta4tau(0.0, (2.0 * x * x * n)/3.141592653589793)
def quantile_kolmogorov_smirnov(dist, p):
    error_result = [0.0]
    n = dist.number_of_observations()
    if 0 == int(check_probability(function_13(), p, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_df(function_13(), n, (error_result, 0))):
        return error_result[0]
    return kolmogorov_smirnov_quantile_imp(dist, p, 1.0 - p, function_13())
def quantile_kolmogorov_smirnov_complement(c):
    dist = c.dist
    n = dist.number_of_observations()
    error_result = [0.0]
    q = c.param
    if 0 == int(check_probability(function_14(), q, (error_result, 0))):
        return error_result[0]
    if 0 == int(check_df(function_14(), n, (error_result, 0))):
        return error_result[0]
    return kolmogorov_smirnov_quantile_imp(dist, 1.0 - q, q, function_14())
def mode_kolmogorov_smirnov(dist):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_df(function_17(), n, (error_result, 0))):
        return error_result[0]
    k = kolmogorov_smirnov_mode_constant()
    if not kolmogorov_smirnov_use_constants():
        eps = 2.220446049250313e-16
        pi2 = 9.869604401089358
        u = k * k
        for iter_ in range(100):
            G = 0.0
            dG = 0.0
            term = 0.0
            i = 0
            while True:
                a = (float(i) + 0.5) * (float(i) + 0.5) * pi2
                e = _exp(_div(-a, 2.0 * u))
                poly = _div(a * a, 2.0 * u) - (5.0 * a)/2.0 + u
                term = e * poly
                G += term
                dG += e * (_div(a, 2.0 * u * u) * poly - _div(a * a, 2.0 * u * u) + 1.0)
                i += 1
                if not (not (abs(term) <= eps * abs(G))): break
            step = _div(G, dG)
            u -= step
            if abs(step) <= eps * u:
                break
        k = _sqrt(u)
    return _div(k, _sqrt(n))
def median_kolmogorov_smirnov(dist):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_df(function_16(), n, (error_result, 0))):
        return error_result[0]
    if not kolmogorov_smirnov_use_constants():
        return quantile_kolmogorov_smirnov(dist, 0.5)
    return _div(kolmogorov_smirnov_median_constant(), _sqrt(n))
def mean_kolmogorov_smirnov(dist):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_df(function_15(), n, (error_result, 0))):
        return error_result[0]
    return _div(0.8687311606361592, _sqrt(n))
def variance_kolmogorov_smirnov(dist):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_df(function_18(), n, (error_result, 0))):
        return error_result[0]
    return _div(0.1355464079277302, 2.0 * n)
def skewness_kolmogorov_smirnov(dist):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_df(function_19(), n, (error_result, 0))):
        return error_result[0]
    if kolmogorov_smirnov_use_constants():
        return kolmogorov_smirnov_skewness_constant()
    ex3 = _div(_div(0.8474371372055299, n), _sqrt(n))
    mean_v = mean_kolmogorov_smirnov(dist)
    var = variance_kolmogorov_smirnov(dist)
    return _div(_div(ex3 - 3.0 * mean_v * var - mean_v * mean_v * mean_v, var), _sqrt(var))
def kurtosis_excess_kolmogorov_smirnov(dist):
    n = dist.number_of_observations()
    error_result = [0.0]
    if 0 == int(check_df(function_20(), n, (error_result, 0))):
        return error_result[0]
    if kolmogorov_smirnov_use_constants():
        return kolmogorov_smirnov_kurtosis_excess_constant()
    ex4 = _div(_div(0.9470328294972459, n), n)
    mean_v = mean_kolmogorov_smirnov(dist)
    var = variance_kolmogorov_smirnov(dist)
    skew = skewness_kolmogorov_smirnov(dist)
    return _div(_div(ex4 - 4.0 * mean_v * skew * var * _sqrt(var) - 6.0 * mean_v * mean_v * var - mean_v * mean_v * mean_v * mean_v, var), var) - 3.0
def kurtosis_kolmogorov_smirnov(dist):
    return kurtosis_excess_kolmogorov_smirnov(dist) + 3.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_df, check_probability, check_x_not_NaN
from ..special_functions.jacobi_theta import jacobi_theta4m1, jacobi_theta4tau
from ..special_functions.log1p import log1p_2
from ..tools.compensated_arithmetic import two_product
from ..tools.roots import newton_raphson_iterate_4, newton_raphson_iterate_5
