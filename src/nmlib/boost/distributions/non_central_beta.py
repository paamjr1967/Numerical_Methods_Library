"""non_central_beta

Copyright John Maddock 2008.
Copyright Matt Borland 2024.

Translated from boost/math/distributions/non_central_beta.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _sign

def non_central_beta_p(a, b, lam, x, y, init_val):
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    l2 = lam/2.0
    k = lltrunc_3(l2)
    if k == 0:
        k = 1
    pois = gamma_p_derivative(float(k + 1), l2)
    if pois == 0.0:
        return init_val
    xterm = [0.0]
    beta = ibeta_imp(a + float(k), b, x, False, True, (xterm, 0)) if x < y else ibeta_imp(b, a + float(k), y, True, True, (xterm, 0))
    while abs(beta * pois) < 2.2250738585072014e-308:
        if k == 0 or pois == 0.0:
            return init_val
        k = _idiv(k, 2)
        pois = gamma_p_derivative(float(k + 1), l2)
        beta = ibeta_imp(a + float(k), b, x, False, True, (xterm, 0)) if x < y else ibeta_imp(b, a + float(k), y, True, True, (xterm, 0))
    xterm[0] *= _div(y, a + b + float(k) - 1.0)
    poisf = pois
    betaf = beta
    xtermf = xterm[0]
    sum_ = init_val
    if beta == 0.0 and xterm[0] == 0.0:
        return init_val
    last_term = 0.0
    count = k & 0xffffffffffffffff
    for i in range(k, 0 - 1, -1):
        term = beta * pois
        sum_ += term
        if (abs(_div(term, sum_)) < errtol and abs(last_term) >= abs(term)) or term == 0.0:
            count = (k - i) & 0xffffffffffffffff
            break
        pois *= _div(float(i), l2)
        beta += xterm[0]
        if a + b + float(i) != 2.0:
            xterm[0] *= _div(a + float(i) - 1.0, x * (a + b + float(i) - 2.0))
        last_term = term
    last_term = 0.0
    betaf_lim = betaf * 2.220446049250313e-16 * 4.0
    i2 = k + 1
    while True:
        poisf *= _div(l2, float(i2))
        xtermf *= _div(x * (a + b + float(i2) - 2.0), a + float(i2) - 1.0)
        betaf -= xtermf
        if betaf < betaf_lim:
            break
        term2 = poisf * betaf
        sum_ += term2
        if (abs(_div(term2, sum_)) < errtol and abs(last_term) >= abs(term2)) or term2 == 0.0:
            break
        last_term = term2
        if (((count + (i2 & 0xffffffffffffffff)) & 0xffffffffffffffff) - (k & 0xffffffffffffffff)) & 0xffffffffffffffff > max_iter:
            return _raise_evaluation_error('cdf(non_central_beta_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        i2 += 1
    return sum_
def non_central_beta_q(a, b, lam, x, y, init_val):
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    l2 = lam/2.0
    k = lltrunc_3(l2)
    pois = 0.0
    if k <= 30:
        if a + b > 1.0:
            k = 0
        elif k == 0:
            k = 1
    if k == 0:
        pois = _exp(-l2)
    else:
        pois = gamma_p_derivative(float(k + 1), l2)
    if pois == 0.0:
        return init_val
    xterm = [0.0]
    beta = ibeta_imp(a + float(k), b, x, True, True, (xterm, 0)) if x < y else ibeta_imp(b, a + float(k), y, False, True, (xterm, 0))
    xterm[0] *= _div(y, a + b + float(k) - 1.0)
    poisf = pois
    betaf = beta
    xtermf = xterm[0]
    sum_ = init_val
    if beta == 0.0 and xterm[0] == 0.0:
        return init_val
    last_term = 0.0
    count = 0
    i = k + 1
    while True:
        poisf *= _div(l2, float(i))
        xtermf *= _div(x * (a + b + float(i - 2)), a + float(i - 1))
        betaf += xtermf
        term = poisf * betaf
        sum_ += term
        if abs(_div(term, sum_)) < errtol and last_term >= term:
            count = (i - k) & 0xffffffffffffffff
            break
        if (i - k) & 0xffffffffffffffff > max_iter:
            return _raise_evaluation_error('cdf(non_central_beta_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        last_term = term
        i += 1
    for i2 in range(k, 0 - 1, -1):
        term2 = beta * pois
        sum_ += term2
        if abs(_div(term2, sum_)) < errtol:
            break
        if (((count + (k & 0xffffffffffffffff)) & 0xffffffffffffffff) - (i2 & 0xffffffffffffffff)) & 0xffffffffffffffff > max_iter:
            return _raise_evaluation_error('cdf(non_central_beta_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        pois *= _div(float(i2), l2)
        beta -= xterm[0]
        if a + b + float(i2) - 2.0 != 0.0:
            xterm[0] *= _div(a + float(i2) - 1.0, x * (a + b + float(i2) - 2.0))
    return sum_
def non_central_beta_cdf(x, y, a, b, l, invert):
    if x == 0.0:
        return 1.0 if invert else 0.0
    if y == 0.0:
        return 0.0 if invert else 1.0
    result = 0.0
    c = a + b + l/2.0
    cross = _div(a + l/2.0, c) - _div(b, c) * _div(l, 2.0 * c * c)
    if l == 0.0:
        if x < y:
            return cdf_beta_complement(complement(beta_distribution().init(a, b), x)) if invert else cdf_beta(beta_distribution().init(a, b), x)
        return cdf_beta(beta_distribution().init(b, a), y) if invert else cdf_beta_complement(complement(beta_distribution().init(b, a), y))
    elif x > cross:
        result = non_central_beta_q(a, b, l, x, y, float(0 if invert else -1))
        invert = not invert
    else:
        result = non_central_beta_p(a, b, l, x, y, float(-1 if invert else 0))
    if invert:
        result = -result
    return checked_narrowing_cast(result, 'boost::math::non_central_beta_cdf<%1%>(%1%, %1%, %1%)')
class nc_beta_quantile_functor():
    def __init__(self, d, t, c):
        self.dist = _cp(d)
        self.target = t
        self.comp = c
    def __call__(self, x):
        return self.target - cdf_non_central_beta_complement(complement(self.dist, x)) if self.comp else cdf_non_central_beta(self.dist, x) - self.target
def bracket_and_solve_root_01(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root_01<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                b = _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b)
                return [a, b]
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % 20 == 0:
                factor *= 2.0
            a = b
            fa = fb
            b = 1.0 - _div(1.0 - b, factor)
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                a = _raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a)
                return [a, b]
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % 20 == 0:
                factor *= 2.0
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_5(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def nc_beta_quantile(dist, p, comp):
    function = 'quantile(non_central_beta_distribution<%1%>, %1%)'
    a = dist.alpha()
    b = dist.beta()
    l = dist.non_centrality()
    r = [0.0]
    if ((not check_alpha(function, a, (r, 0)) or not check_beta(function, b, (r, 0))) or not check_non_centrality(function, l, (r, 0))) or not check_probability(function, p, (r, 0)):
        return r[0]
    if p == 0.0:
        return 1.0 if comp else 0.0
    if p == 1.0:
        return 1.0 if not comp else 0.0
    c = a + b + l/2.0
    mean = 1.0 - _div(b, c) * (1.0 + _div(l, 2.0 * c * c))
    guess = mean
    f = nc_beta_quantile_functor(non_central_beta_distribution().init(a, b, l), p, comp)
    tol = eps_tolerance(53)
    max_iter = [200]
    ir = bracket_and_solve_root_01(_cp(f), guess, 2.5, True, _cp(tol), (max_iter, 0))
    result = ir[0] + (ir[1] - ir[0])/2.0
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function, 'Unable to locate solution in a reasonable time: either there is no answer to quantile of the non central beta distribution or the answer is infinite.  Current best guess is %1%', checked_narrowing_cast(result, function))
    return checked_narrowing_cast(result, function)
def non_central_beta_pdf(a, b, lam, x, y):
    if x == 0.0 or y == 0.0:
        return 0.0
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    l2 = lam/2.0
    k = lltrunc_3(l2)
    pois = gamma_p_derivative(float(k + 1), l2)
    beta = ibeta_derivative(a + float(k), b, x) if x < y else ibeta_derivative(b, a + float(k), y)
    while abs(beta * pois) < 2.2250738585072014e-308:
        if k == 0 or pois == 0.0:
            return 0.0
        k = _idiv(k, 2)
        pois = gamma_p_derivative(float(k + 1), l2)
        beta = ibeta_derivative(a + float(k), b, x) if x < y else ibeta_derivative(b, a + float(k), y)
    sum_ = 0.0
    poisf = pois
    betaf = beta
    count = k & 0xffffffffffffffff
    ratio = 0.0
    old_ratio = 0.0
    for i in range(k, 0 - 1, -1):
        term = beta * pois
        sum_ += term
        ratio = abs(_div(term, sum_))
        if (ratio < errtol and ratio < old_ratio) or term == 0.0:
            count = (k - i) & 0xffffffffffffffff
            break
        ratio = old_ratio
        pois *= _div(float(i), l2)
        if a + b + float(i) != 1.0:
            beta *= _div(a + float(i) - 1.0, x * (a + float(i) + b - 1.0))
    old_ratio = 0.0
    i2 = k + 1
    while True:
        poisf *= _div(l2, float(i2))
        betaf *= _div(x * (a + b + float(i2) - 1.0), a + float(i2) - 1.0)
        term2 = poisf * betaf
        sum_ += term2
        ratio = abs(_div(term2, sum_))
        if (ratio < errtol and ratio < old_ratio) or term2 == 0.0:
            break
        old_ratio = ratio
        if (((count + (i2 & 0xffffffffffffffff)) & 0xffffffffffffffff) - (k & 0xffffffffffffffff)) & 0xffffffffffffffff > max_iter:
            return _raise_evaluation_error('pdf(non_central_beta_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        i2 += 1
    return sum_
def nc_beta_pdf_non_central_beta(dist, x):
    function = 'pdf(non_central_beta_distribution<%1%>, %1%)'
    a = dist.alpha()
    b = dist.beta()
    l = dist.non_centrality()
    r = [0.0]
    if ((not check_alpha(function, a, (r, 0)) or not check_beta(function, b, (r, 0))) or not check_non_centrality(function, l, (r, 0))) or not check_x_2(function, x, (r, 0)):
        return r[0]
    if l == 0.0:
        return pdf_beta(beta_distribution().init(dist.alpha(), dist.beta()), x)
    return checked_narrowing_cast(non_central_beta_pdf(a, b, l, x, 1.0 - x), 'function')
def nc_beta_pdf_non_central_beta_2(dist, x):
    function = 'pdf(non_central_beta_distribution<%1%>, %1%)'
    a = dist.alpha()
    b = dist.beta()
    l = dist.non_centrality()
    r = [0.0]
    if ((not check_alpha(function, a, (r, 0)) or not check_beta(function, b, (r, 0))) or not check_non_centrality(function, l, (r, 0))) or not check_x_2(function, x, (r, 0)):
        return r[0]
    if l == 0.0:
        return pdf_beta_2(beta_distribution_2(dist.alpha(), dist.beta()), x)
    return checked_narrowing_cast(non_central_beta_pdf(a, b, l, x, 1.0 - x), 'function')
class hypergeometric_2F2_sum():
    def __init__(self, a1_, a2_, b1_, b2_, z_):
        self.a1 = a1_
        self.a2 = a2_
        self.b1 = b1_
        self.b2 = b2_
        self.z = z_
        self.term = 1.0
        self.k = 0.0
    def __call__(self):
        result = self.term
        self.term *= _div(self.a1 * self.a2, self.b1 * self.b2)
        self.a1 += 1.0
        self.a2 += 1.0
        self.b1 += 1.0
        self.b2 += 1.0
        self.k += 1.0
        self.term = _div(self.term, self.k)
        self.term *= self.z
        return result
def hypergeometric_2F2(a1, a2, b1, b2, z):
    function = 'boost::math::detail::hypergeometric_2F2<%1%>(%1%,%1%,%1%,%1%,%1%)'
    s = hypergeometric_2F2_sum(a1, a2, b1, b2, z)
    max_iter = [1000000]
    result = sum_series_25(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations(function, max_iter[0])
    return checked_narrowing_cast(result, function)
class non_central_beta_distribution():
    def __init__(self):
        self.a = 0.0
        self.b = 0.0
        self.ncp = 0.0
    def init(self, a_, b_, lambda_):
        self.a = a_
        self.b = b_
        self.ncp = lambda_
        function = 'boost::math::non_central_beta_distribution<%1%>::non_central_beta_distribution(%1%,%1%)'
        r = [0.0]
        check_alpha(function, self.a, (r, 0))
        check_beta(function, self.b, (r, 0))
        check_non_centrality(function, lambda_, (r, 0))
        return self
    def alpha(self):
        return self.a
    def beta(self):
        return self.b
    def non_centrality(self):
        return self.ncp
class non_central_beta_distribution_2():
    def __init__(self, a_, b_, lambda_):
        self.a = a_
        self.b = b_
        self.ncp = lambda_
        function = 'boost::math::non_central_beta_distribution<%1%>::non_central_beta_distribution(%1%,%1%)'
        r = [0.0]
        check_alpha(function, self.a, (r, 0))
        check_beta(function, self.b, (r, 0))
        check_non_centrality(function, lambda_, (r, 0))
    def alpha(self):
        return self.a
    def beta(self):
        return self.b
    def non_centrality(self):
        return self.ncp
def support_non_central_beta(_a):
    return [0.0, 1.0]
def mode_non_central_beta(dist):
    function = 'mode(non_central_beta_distribution<%1%> const&)'
    a = dist.alpha()
    b = dist.beta()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_alpha(function, a, (r, 0)) or not check_beta(function, b, (r, 0))) or not check_non_centrality(function, l, (r, 0)):
        return r[0]
    c = a + b + l/2.0
    mean = 1.0 - _div(b, c) * (1.0 + _div(l, 2.0 * c * c))
    return generic_find_mode_01(dist, mean, function)
def mean_non_central_beta(dist):
    a = dist.alpha()
    b = dist.beta()
    d = dist.non_centrality()
    apb = a + b
    return _div(_exp((-d)/2.0) * a * hypergeometric_2F2(1.0 + a, apb, a, 1.0 + apb, d/2.0), apb)
def variance_non_central_beta(dist):
    a = dist.alpha()
    b = dist.beta()
    d = dist.non_centrality()
    apb = a + b
    result = hypergeometric_2F2(1.0 + a, apb, a, 1.0 + apb, d/2.0)
    result *= _div(result * -_exp(-d) * a * a, apb * apb)
    result += _div(_exp((-d)/2.0) * a * (1.0 + a) * hypergeometric_2F2(2.0 + a, apb, a, 2.0 + apb, d/2.0), apb * (1.0 + apb))
    return result
def skewness_non_central_beta(_a):
    function = 'boost::math::non_central_beta_distribution<%1%>::skewness()'
    return _raise_evaluation_error(function, 'This function is not yet implemented, the only sensible result is %1%.', _nan)
def kurtosis_excess_non_central_beta(_a):
    function = 'boost::math::non_central_beta_distribution<%1%>::kurtosis_excess()'
    return _raise_evaluation_error(function, 'This function is not yet implemented, the only sensible result is %1%.', _nan)
def kurtosis_non_central_beta(dist):
    return kurtosis_excess_non_central_beta(dist) + 3.0
def pdf_non_central_beta(dist, x):
    return nc_beta_pdf_non_central_beta(dist, x)
def pdf_non_central_beta_2(dist, x):
    return nc_beta_pdf_non_central_beta_2(dist, x)
def cdf_non_central_beta(dist, x):
    function = 'boost::math::non_central_beta_distribution<%1%>::cdf(%1%)'
    a = dist.alpha()
    b = dist.beta()
    l = dist.non_centrality()
    r = [0.0]
    if ((not check_alpha(function, a, (r, 0)) or not check_beta(function, b, (r, 0))) or not check_non_centrality(function, l, (r, 0))) or not check_x_2(function, x, (r, 0)):
        return r[0]
    if l == 0.0:
        return cdf_beta(beta_distribution().init(a, b), x)
    return non_central_beta_cdf(x, 1.0 - x, a, b, l, False)
def cdf_non_central_beta_complement(c):
    function = 'boost::math::non_central_beta_distribution<%1%>::cdf(%1%)'
    dist = c.dist
    a = dist.alpha()
    b = dist.beta()
    l = dist.non_centrality()
    x = c.param
    r = [0.0]
    if ((not check_alpha(function, a, (r, 0)) or not check_beta(function, b, (r, 0))) or not check_non_centrality(function, l, (r, 0))) or not check_x_2(function, x, (r, 0)):
        return r[0]
    if l == 0.0:
        return cdf_beta_complement(complement(beta_distribution().init(a, b), x))
    return non_central_beta_cdf(x, 1.0 - x, a, b, l, True)
def quantile_non_central_beta(dist, p):
    return nc_beta_quantile(dist, p, False)
def quantile_non_central_beta_complement(c):
    return nc_beta_quantile(c.dist, c.param, True)

# names of other modules; imported last because the modules refer to each other
from ..distributions.beta import beta_distribution, beta_distribution_2, cdf_beta, cdf_beta_complement, check_alpha, check_beta, check_x_2, pdf_beta, pdf_beta_2
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_non_centrality, check_probability
from ..distributions.detail.generic_mode import generic_find_mode_01
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.beta import ibeta_derivative, ibeta_imp
from ..special_functions.gamma import gamma_p_derivative
from ..special_functions.trunc import lltrunc_3
from ..tools.series import sum_series_25
from ..tools.toms748_solve import eps_tolerance, toms748_solve_5
