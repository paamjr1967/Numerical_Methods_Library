"""non_central_chi_squared

Copyright John Maddock 2008.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/non_central_chi_squared.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def non_central_chi_square_q(x, f, theta, init_sum):
    if x == 0.0:
        return 1.0
    lambda_ = theta/2.0
    del_ = f/2.0
    y = x/2.0
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    sum_ = init_sum
    k = llround(lambda_)
    poisf = gamma_p_derivative(float(1 + k), lambda_)
    poisb = _div(poisf * float(k), lambda_)
    gamf = gamma_q(del_ + float(k), y)
    xtermf = gamma_p_derivative(del_ + 1.0 + float(k), y)
    xtermb = _div(xtermf * (del_ + float(k)), y)
    gamb = gamf - xtermb
    i = 0
    i = k
    while (i - k) & 0xffffffffffffffff < max_iter:
        term = poisf * gamf
        sum_ += term
        poisf *= _div(lambda_, float(i + 1))
        gamf += xtermf
        xtermf *= _div(y, del_ + float(i) + 1.0)
        if (sum_ == 0.0 or abs(_div(term, sum_)) < errtol) and term >= poisf * gamf:
            break
        i += 1
    if (i - k) & 0xffffffffffffffff >= max_iter:
        return _raise_evaluation_error('cdf(non_central_chi_squared_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
    i = k - 1
    while i >= 0:
        term2 = poisb * gamb
        sum_ += term2
        poisb *= _div(float(i), lambda_)
        xtermb *= _div(del_ + float(i), y)
        gamb -= xtermb
        if sum_ == 0.0 or abs(_div(term2, sum_)) < errtol:
            break
        i -= 1
    return sum_
def non_central_chi_square_p_ding(x, f, theta, init_sum):
    if x == 0.0:
        return 0.0
    tk = gamma_p_derivative(f/2.0 + 1.0, x/2.0)
    lambda_ = theta/2.0
    vk = _exp(-lambda_)
    uk = vk
    sum_ = init_sum + tk * vk
    if sum_ == 0.0:
        return sum_
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    i = 0
    lterm = 0.0
    term = 0.0
    i = 1
    while i & 0xffffffffffffffff < max_iter:
        tk = _div(tk * x, f + float(2 * i))
        uk = _div(uk * lambda_, float(i))
        vk = vk + uk
        lterm = term
        term = vk * tk
        sum_ += term
        if abs(_div(term, sum_)) < errtol and term <= lterm:
            break
        i += 1
    if i & 0xffffffffffffffff >= max_iter:
        return _raise_evaluation_error('cdf(non_central_chi_squared_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
    return sum_
def non_central_chi_square_p(y, n, lambda_, init_sum):
    if y == 0.0:
        return 0.0
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    errorf = 0.0
    errorb = 0.0
    x = y/2.0
    del_ = lambda_/2.0
    k = llround(del_)
    a = n/2.0 + float(k)
    gamkf = gamma_p(a, x)
    if lambda_ == 0.0:
        return gamkf
    gamkb = gamkf
    poiskf = gamma_p_derivative(float(k + 1), del_)
    poiskb = poiskf
    xtermf = gamma_p_derivative(a, x)
    xtermb = _div(xtermf * x, a)
    sum_ = init_sum + poiskf * gamkf
    if sum_ == 0.0:
        return sum_
    i = 1
    while i <= k:
        xtermb *= _div(a - float(i) + 1.0, x)
        gamkb += xtermb
        poiskb = _div(poiskb * float(k - i + 1), del_)
        errorf = errorb
        errorb = gamkb * poiskb
        sum_ += errorb
        if abs(_div(errorb, sum_)) < errtol and errorb <= errorf:
            break
        i += 1
    i = 1
    while True:
        xtermf = _div(xtermf * x, a + float(i) - 1.0)
        gamkf = gamkf - xtermf
        poiskf = _div(poiskf * del_, float(k + i))
        errorf = poiskf * gamkf
        sum_ += errorf
        i += 1
        if not (abs(_div(errorf, sum_)) > errtol and i & 0xffffffffffffffff < max_iter): break
    if i & 0xffffffffffffffff >= max_iter:
        return _raise_evaluation_error('cdf(non_central_chi_squared_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
    return sum_
def non_central_chi_square_pdf(x, n, lambda_):
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    x2 = x/2.0
    n2 = n/2.0
    l2 = lambda_/2.0
    sum_ = 0.0
    k = lltrunc_3(l2)
    pois = gamma_p_derivative(float(k + 1), l2) * gamma_p_derivative_2(n2 + float(k), x2)
    if pois == 0.0:
        return 0.0
    poisb = pois
    i = k
    while True:
        sum_ += pois
        if _div(pois, sum_) < errtol:
            break
        if (i - k) & 0xffffffffffffffff >= max_iter:
            return _raise_evaluation_error('pdf(non_central_chi_squared_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        pois *= _div(l2 * x2, float(i + 1) * (n2 + float(i)))
        i += 1
    for i2 in range(k - 1, 0 - 1, -1):
        poisb *= _div(float(i2 + 1) * (n2 + float(i2)), l2 * x2)
        sum_ += poisb
        if _div(poisb, sum_) < errtol:
            break
    return sum_/2.0
def non_central_chi_squared_cdf(x, k, l, invert):
    result = 0.0
    if l == 0.0:
        return cdf_chi_squared(chi_squared_distribution().init(k), x) if int(invert) == 0 else cdf_chi_squared_complement(complement(chi_squared_distribution().init(k), x))
    elif x > k + l:
        result = non_central_chi_square_q(x, k, l, float(0 if invert else -1))
        invert = not invert
    elif l < 200.0:
        result = non_central_chi_square_p_ding(x, k, l, float(-1 if invert else 0))
    else:
        result = non_central_chi_square_p(x, k, l, float(-1 if invert else 0))
    if invert:
        result = -result
    return checked_narrowing_cast(result, 'boost::math::non_central_chi_squared_cdf<%1%>(%1%, %1%, %1%)')
def nccs_quantile(dist, p, comp):
    function = 'quantile(non_central_chi_squared_distribution<%1%>, %1%)'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0))) or not check_probability(function, p, (r, 0)):
        return r[0]
    if p == 0.0:
        return _raise_overflow_error(function, None) if comp else 0.0
    if p == 1.0:
        return 0.0 if comp else _raise_overflow_error(function, None)
    b = _div(-(l * l), k + 3.0 * l)
    c = _div(k + 3.0 * l, k + 2.0 * l)
    ff = _div(k + 2.0 * l, c * c)
    guess = 0.0
    if comp:
        guess = b + c * quantile_chi_squared_complement(complement(chi_squared_distribution().init(ff), p))
    else:
        guess = b + c * quantile_chi_squared(chi_squared_distribution().init(ff), p)
    if guess < 0.005:
        pp = 1.0 - p if comp else p
        guess = _pow(_pow(2.0, k/2.0 - 1.0) * _exp(l/2.0) * pp * k * tgamma_5(k/2.0), _div(2.0, k))
        if guess == 0.0:
            guess = 2.2250738585072014e-308
    result = generic_quantile_non_central_chi_squared(non_central_chi_squared_distribution().init(k, l), p, guess, comp, function)
    return checked_narrowing_cast(result, function)
def nccs_pdf(dist, x):
    function = 'pdf(non_central_chi_squared_distribution<%1%>, %1%)'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0))) or not check_positive_x(function, x, (r, 0)):
        return r[0]
    if l == 0.0:
        return pdf_chi_squared(chi_squared_distribution().init(dist.degrees_of_freedom()), x)
    if x == 0.0:
        return 0.0
    if l > 50.0:
        r[0] = non_central_chi_square_pdf(x, k, l)
    else:
        r[0] = _log(_div(x, l)) * (k/4.0 - 0.5) - (x + l)/2.0
        if abs(r[0]) >= log_max_value()/4.0:
            r[0] = non_central_chi_square_pdf(x, k, l)
        else:
            r[0] = _exp(r[0])
            r[0] = 0.5 * r[0] * cyl_bessel_i(k/2.0 - 1.0, _sqrt(l * x))
    return checked_narrowing_cast(r[0], function)
class non_central_chi_squared_distribution():
    def __init__(self):
        self.df = 0.0
        self.ncp = 0.0
    def init(self, df_, lambda_):
        self.df = df_
        self.ncp = lambda_
        function = 'boost::math::non_central_chi_squared_distribution<%1%>::non_central_chi_squared_distribution(%1%,%1%)'
        r = [0.0]
        check_df(function, self.df, (r, 0))
        check_non_centrality(function, self.ncp, (r, 0))
        return self
    def degrees_of_freedom(self):
        return self.df
    def non_centrality(self):
        return self.ncp
def range__non_central_chi_squared(_a):
    return [0.0, 1.7976931348623157e+308]
def support_non_central_chi_squared(_a):
    return [0.0, 1.7976931348623157e+308]
def mean_non_central_chi_squared(dist):
    function = 'boost::math::non_central_chi_squared_distribution<%1%>::mean()'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    return k + l
def mode_non_central_chi_squared(dist):
    function = 'mode(non_central_chi_squared_distribution<%1%> const&)'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    asymptotic_mode = k < l/4.0
    starting_point = k + l - 3.0 if asymptotic_mode else 1.0 + k
    return generic_find_mode_non_central_chi_squared(dist, starting_point, function, 0.0)
def variance_non_central_chi_squared(dist):
    function = 'boost::math::non_central_chi_squared_distribution<%1%>::variance()'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    return 2.0 * (2.0 * l + k)
def skewness_non_central_chi_squared(dist):
    function = 'boost::math::non_central_chi_squared_distribution<%1%>::skewness()'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    return _pow(_div(2.0, k + 2.0 * l), 1.5) * (k + 3.0 * l)
def kurtosis_excess_non_central_chi_squared(dist):
    function = 'boost::math::non_central_chi_squared_distribution<%1%>::kurtosis_excess()'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    return _div(12.0 * (k + 4.0 * l), (k + 2.0 * l) * (k + 2.0 * l))
def kurtosis_non_central_chi_squared(dist):
    return kurtosis_excess_non_central_chi_squared(dist) + 3.0
def pdf_non_central_chi_squared(dist, x):
    return nccs_pdf(dist, x)
def cdf_non_central_chi_squared(dist, x):
    function = 'boost::math::non_central_chi_squared_distribution<%1%>::cdf(%1%)'
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0))) or not check_positive_x(function, x, (r, 0)):
        return r[0]
    return non_central_chi_squared_cdf(x, k, l, False)
def cdf_non_central_chi_squared_complement(c):
    function = 'boost::math::non_central_chi_squared_distribution<%1%>::cdf(%1%)'
    dist = c.dist
    x = c.param
    k = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df(function, k, (r, 0)) or not check_non_centrality(function, l, (r, 0))) or not check_positive_x(function, x, (r, 0)):
        return r[0]
    return non_central_chi_squared_cdf(x, k, l, True)
def quantile_non_central_chi_squared(dist, p):
    return nccs_quantile(dist, p, False)
def quantile_non_central_chi_squared_complement(c):
    return nccs_quantile(c.dist, c.param, True)

# names of other modules; imported last because the modules refer to each other
from ..distributions.chi_squared import cdf_chi_squared, cdf_chi_squared_complement, chi_squared_distribution, pdf_chi_squared, quantile_chi_squared, quantile_chi_squared_complement
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_df, check_non_centrality, check_positive_x, check_probability
from ..distributions.detail.generic_mode import generic_find_mode_non_central_chi_squared
from ..distributions.detail.generic_quantile import generic_quantile_non_central_chi_squared
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.bessel import cyl_bessel_i
from ..special_functions.gamma import gamma_p, gamma_p_derivative, gamma_p_derivative_2, gamma_q, tgamma_5
from ..special_functions.round import llround
from ..special_functions.trunc import lltrunc_3
from ..tools.precision import log_max_value
