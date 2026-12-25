"""non_central_t

Copyright John Maddock 2008.

Translated from boost/math/distributions/non_central_t.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isinf, _sign

_function_21 = None
def function_21():
    global _function_21
    if _function_21 is None:
        _function_21 = 'quantile(const non_central_t_distribution<%1%>, %1%)'
    return _function_21
_function_22 = None
def function_22():
    global _function_22
    if _function_22 is None:
        _function_22 = 'quantile(const complement(non_central_t_distribution<%1%>, %1%))'
    return _function_22
_function_23 = None
def function_23():
    global _function_23
    if _function_23 is None:
        _function_23 = 'mode(non_central_t_distribution<%1%> const&)'
    return _function_23
def non_central_t2_p(v, delta, x, y, init_val):
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    d2 = (delta * delta)/2.0
    k = lltrunc_3(d2)
    pois = 0.0
    if k == 0:
        k = 1
    pois = (gamma_p_derivative(float(k + 1), d2) * tgamma_delta_ratio_2(float(k + 1), 0.5) * delta)/1.4142135623730951
    if pois == 0.0:
        return init_val
    xterm = [0.0]
    beta = 0.0
    beta = ibeta_imp(float(k + 1), v/2.0, x, False, True, (xterm, 0)) if x < y else ibeta_imp(v/2.0, float(k + 1), y, True, True, (xterm, 0))
    while abs(beta * pois) < 2.2250738585072014e-308:
        if k == 0 or pois == 0.0:
            return init_val
        k = _idiv(k, 2)
        pois = (gamma_p_derivative(float(k + 1), d2) * tgamma_delta_ratio_2(float(k + 1), 0.5) * delta)/1.4142135623730951
        beta = ibeta_imp(float(k + 1), v/2.0, x, False, True, (xterm, 0)) if x < y else ibeta_imp(v/2.0, float(k + 1), y, True, True, (xterm, 0))
    xterm[0] *= _div(y, v/2.0 + float(k))
    poisf = pois
    betaf = beta
    xtermf = xterm[0]
    sum_ = init_val
    if xterm[0] == 0.0 and beta == 0.0:
        return init_val
    count = 0
    last_term = 0.0
    for i in range(k, 0 - 1, -1):
        term = beta * pois
        sum_ += term
        if (abs(last_term) > abs(term) and abs(_div(term, sum_)) < errtol) or (v == 2.0 and i == 0):
            break
        last_term = term
        pois *= _div(_f32(float(i)) + 0.5, d2)
        beta += xterm[0]
        xterm[0] *= _div(float(i), x * (v/2.0 + float(i) - 1.0))
        count += 1
    last_term = 0.0
    betaf_lim = betaf * 2.220446049250313e-16 * 4.0
    i2 = k + 1
    while True:
        poisf *= _div(d2, _f32(float(i2)) + 0.5)
        xtermf *= _div(x * (v/2.0 + float(i2) - 1.0), float(i2))
        betaf -= xtermf
        if betaf < betaf_lim:
            break
        term2 = poisf * betaf
        sum_ += term2
        if abs(last_term) >= abs(term2) and abs(_div(term2, sum_)) < errtol:
            break
        last_term = term2
        count += 1
        if count > max_iter:
            return _raise_evaluation_error('cdf(non_central_t_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        i2 += 1
    return sum_
def non_central_t2_q(v, delta, x, y, init_val):
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    d2 = (delta * delta)/2.0
    k = lltrunc_3(d2)
    if k == 0:
        k = 1
    pois = 0.0
    if (k < 170 and d2 < log_max_value()) and _log(d2) * float(k) < log_max_value():
        pois = _exp(-d2)
        pois *= _pow(d2, float(k))
        pois = _div(pois, tgamma_5(float(k + 1) + 0.5))
        pois *= delta/1.4142135623730951
    else:
        pois = (gamma_p_derivative(float(k + 1), d2) * tgamma_delta_ratio_2(float(k + 1), 0.5) * delta)/1.4142135623730951
    if pois == 0.0:
        return init_val
    xterm = [0.0]
    beta = 0.0
    if k != 0:
        beta = ibeta_imp(float(k + 1), v/2.0, x, True, True, (xterm, 0)) if x < y else ibeta_imp(v/2.0, float(k + 1), y, False, True, (xterm, 0))
        xterm[0] *= _div(y, v/2.0 + float(k))
    else:
        beta = _pow(y, v/2.0)
        xterm[0] = beta
    poisf = pois
    betaf = beta
    xtermf = xterm[0]
    sum_ = init_val
    if xterm[0] == 0.0 and beta == 0.0:
        return init_val
    count = 0
    last_term = 0.0
    i = k + 1
    j = k
    while True:
        poisf *= _div(d2, _f32(float(i)) + 0.5)
        xtermf *= _div(x * (v/2.0 + float(i) - 1.0), float(i))
        betaf += xtermf
        term = poisf * betaf
        if j >= 0:
            term += beta * pois
            pois *= _div(_f32(float(j)) + 0.5, d2)
            beta -= xterm[0]
            if not (v == 2.0 and j == 0):
                xterm[0] *= _div(float(j), x * (v/2.0 + float(j) - 1.0))
        sum_ += term
        if abs(last_term) > abs(term) and abs(_div(term, sum_)) < errtol:
            break
        last_term = term
        if count > max_iter:
            return _raise_evaluation_error('cdf(non_central_t_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        count += 1
        i += 1
        j -= 1
    return sum_
def non_central_t_left_tail_integral(v, delta, t):
    half_v = v/2.0
    t2 = t * t
    eps = 2.220446049250313e-16
    def f1(s):
        e = 0.0
        if abs(s - 1.0) < 0.5:
            d = s - 1.0
            e = v * (log1pmx(d) - (d * d)/2.0) - log1p(d)
        else:
            e = (v - 1.0) * _log(s) - half_v * (s * s - 1.0)
        return (_exp(e) * erfc((t * s + delta)/1.4142135623730951))/2.0
    integrand = f1
    hi = _div(_sqrt(t2 * delta * delta - 2.0 * (v + t2) * _log(eps)) - t * delta, v + t2)
    result = 0.0
    tol = _pow(eps, 0.6666666666666666)
    if v < 2.0:
        G = (lambda s: (_exp(-half_v * (s * s - 1.0)) * erfc((t * s + delta)/1.4142135623730951))/2.0)
        def f2(s):
            a = t * s + delta
            return _pow(s, v) * (v * s * G(s) + (t * _exp(-half_v * (s * s - 1.0) - (a * a)/2.0))/2.5066282746310007)
        integrand_by_parts = f2
        result = _pow(hi, v) * G(hi) + tanh_sinh(15, 8.900295434028806e-308).integrate(integrand_by_parts, 0.0, hi, tol, None, None, None)
        return result * gamma_p_derivative(half_v, half_v)
    disc = t2 * delta * delta + 4.0 * (v + t2) * (v - 1.0)
    m = _div(_sqrt(disc) - t * delta, 2.0 * (v + t2))
    w = 2.0 * _sqrt(_div(-2.0 * _log(eps), v + t2 + _div(v - 1.0, m * m)))
    if m + w > hi:
        hi = m + w
    result = gauss_kronrod_integrate(integrand, m, hi, 15, tol, None, None)
    if m > w:
        result += gauss_kronrod_integrate(integrand, m - w, m, 15, tol, None, None)
    else:
        result += gauss_kronrod_integrate(integrand, 0.0, m, 15, tol, None, None)
    return result * 2.0 * half_v * gamma_p_derivative(half_v, half_v)
def non_central_t_cdf(v, delta, t, invert):
    if _isinf(v):
        n = normal_distribution().init(delta, 1.0)
        return cdf_normal(n, t)
    if t < 0.0:
        t = -t
        delta = -delta
        invert = not invert
    if abs(_div(delta, 4.0 * v)) < 2.220446049250313e-16:
        return cdf_students_t_complement(complement(students_t_distribution().init(v), t - delta)) if invert else cdf_students_t(students_t_distribution().init(v), t - delta)
    x = _div(t * t, v + t * t)
    y = _div(v, v + t * t)
    d2 = delta * delta
    a = 0.5
    b = v/2.0
    c = a + b + d2/2.0
    cross = 1.0 - _div(b, c) * (1.0 + _div(d2, 2.0 * c * c))
    result = 0.0
    if x < cross:
        beta_p = 0.0
        if x != 0.0:
            beta_p = non_central_beta_p(a, b, d2, x, y, 0.0)
            result = non_central_t2_p(v, delta, x, y, beta_p)
            result = result/2.0
        else:
            result = 0.0
        if invert:
            upper = cdf_normal_complement(complement(normal_distribution().init(0.0, 1.0), -delta))
            result = upper - result
            if (delta < 0.0 and x != 0.0) and result < max(beta_p, upper)/8.0:
                return non_central_t_left_tail_integral(v, -delta, t)
            if x != 0.0 and abs(_div(result, beta_p * 2.220446049250313e-16)) < 1000.0:
                t = -t
                delta = -delta
                z = _div(t * (1.0 - _div(1.0, 4.0 * v)) - delta, _sqrt(1.0 + _div(t * t, 2.0 * v)))
                return cdf_normal(normal_distribution().init(0.0, 1.0), z)
            invert = False
        else:
            result += cdf_normal(normal_distribution().init(0.0, 1.0), -delta)
    else:
        invert = not invert
        if x != 0.0:
            result = non_central_beta_q(a, b, d2, x, y, 0.0)
            positive = result
            result = non_central_t2_q(v, delta, x, y, result)
            if (not invert and delta < 0.0) and result < positive/8.0:
                return non_central_t_left_tail_integral(v, -delta, t)
            result = result/2.0
        else:
            result = cdf_normal_complement(complement(normal_distribution().init(0.0, 1.0), -delta))
    if invert:
        result = 1.0 - result
    return result
def non_central_t_quantile(function, v, delta, p, q):
    r = [0.0]
    if (not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, delta * delta, (r, 0))) or not check_probability(function, p, (r, 0)):
        return r[0]
    guess = 0.0
    if _isinf(v) or v > 4503599627370496.0:
        n = normal_distribution().init(delta, 1.0)
        if p < q:
            return quantile_normal(n, p)
        return quantile_normal_complement(complement(n, q))
    elif v > 3.0:
        mean = delta if v > 4503599627370496.0 else delta * _sqrt(v/2.0) * tgamma_delta_ratio_2((v - 1.0) * 0.5, 0.5)
        var = 1.0 if v > 4503599627370496.0 else _div((delta * delta + 1.0) * v, v - 2.0) - mean * mean
        if p < q:
            guess = quantile_normal(normal_distribution().init(mean, var), p)
        else:
            guess = quantile_normal_complement(complement(normal_distribution().init(mean, var), q))
    pzero = non_central_t_cdf(v, delta, 0.0, not (p < q))
    s = 0
    if p < q:
        s = _sign(p - pzero)
    else:
        s = _sign(pzero - q)
    if s != _sign(guess):
        guess = float(s)
    result = generic_quantile_non_central_t(non_central_t_distribution().init(v, delta), p if p < q else q, guess, p >= q, function)
    return checked_narrowing_cast(result, function)
def non_central_t_pdf_integral(x, v, mu):
    integrator = exp_sinh(9)
    integral = _pow(v, v/2.0) * _exp(_div(-v * mu * mu, 2.0 * (x * x + v)))
    if integral != 0.0:
        def f1(y):
            p = 0.0
            if v * _log(y) < log_max_value():
                p = _pow(y, v) * _exp(pow__23(y - _div(mu * x, _sqrt(x * x + v)))/-2.0)
            else:
                p = _exp(_log(y) * v + pow__23(y - _div(mu * x, _sqrt(x * x + v)))/-2.0)
            return p
        integral *= integrator.integrate_2(f1, 1.4901161193847656e-08, None, None, None)
    integral = _div(integral, 1.772453850905516 * tgamma_5(v/2.0) * _pow(2.0, (v - 1.0)/2.0) * _pow(x * x + v, (v + 1.0)/2.0))
    return integral
def non_central_t_pdf_hypergeometric(x, v, mu):
    scale = [0]
    function = 'non central T PDF'
    Av = hypergeometric_1F1_generic_series((v + 1.0)/2.0, 0.5, _div(mu * mu * x * x, 2.0 * (x * x + v)), (scale, 0), function)
    Av = _ldexp(Av, _s32(scale[0]))
    scale[0] = 0
    Bv = hypergeometric_1F1_generic_series(v/2.0 + 1.0, 1.5, _div(mu * mu * x * x, 2.0 * (x * x + v)), (scale, 0), function)
    Bv = _ldexp(Bv, _s32(scale[0]))
    Bv *= tgamma_delta_ratio(v/2.0 + 1.0, -0.5)
    Bv *= _div(1.4142135623730951 * mu * x, _sqrt(x * x + v))
    tolerance = 1.4901161193847656e-08 * Av * 4.0
    Av += Bv
    if Av < tolerance:
        return non_central_t_pdf_integral(x, v, mu)
    Av *= _exp((-mu * mu)/2.0) * _pow(1.0 + _div(x * x, v), (-(v + 1.0))/2.0) * tgamma_delta_ratio(v/2.0 + 0.5, -0.5)
    Av = _div(Av, _sqrt(v) * 1.772453850905516)
    return Av
def non_central_t2_pdf(n, delta, x, y, init_val):
    max_iter = 1000000
    errtol = 2.220446049250313e-16
    d2 = (delta * delta)/2.0
    k = lltrunc_3(d2)
    pois = 0.0
    xterm = 0.0
    if k == 0:
        k = 1
    pois = (gamma_p_derivative(float(k + 1), d2) * tgamma_delta_ratio_2(float(k + 1), 0.5) * delta)/1.4142135623730951
    xterm = ibeta_derivative(float(k + 1), n/2.0, x) if x < y else ibeta_derivative(n/2.0, float(k + 1), y)
    while abs(xterm * pois) < 2.2250738585072014e-308:
        if k == 0:
            return init_val
        k = _idiv(k, 2)
        pois = (gamma_p_derivative(float(k + 1), d2) * tgamma_delta_ratio_2(float(k + 1), 0.5) * delta)/1.4142135623730951
        xterm = ibeta_derivative(float(k + 1), n/2.0, x) if x < y else ibeta_derivative(n/2.0, float(k + 1), y)
    poisf = pois
    xtermf = xterm
    sum_ = init_val
    count = 0
    old_ratio = 1.0
    for i in range(k, 0 - 1, -1):
        term = xterm * pois
        sum_ += term
        ratio = abs(_div(term, sum_))
        if ((ratio < errtol and i != k) and ratio < old_ratio) or term == 0.0:
            break
        old_ratio = ratio
        pois *= _div(_f32(float(i)) + 0.5, d2)
        xterm *= _div(float(i), x * (n/2.0 + float(i)))
        count += 1
        if count > max_iter:
            return _raise_evaluation_error('pdf(non_central_t_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
    old_ratio = 0.0
    i2 = k + 1
    while True:
        poisf *= _div(d2, _f32(float(i2)) + 0.5)
        xtermf *= _div(x * (n/2.0 + float(i2)), float(i2))
        term2 = poisf * xtermf
        sum_ += term2
        ratio2 = abs(_div(term2, sum_))
        if (ratio2 < errtol and ratio2 < old_ratio) or term2 == 0.0:
            break
        count += 1
        old_ratio = ratio2
        if count > max_iter:
            return _raise_evaluation_error('pdf(non_central_t_distribution<%1%>, %1%)', 'Series did not converge, closest value was %1%', sum_)
        i2 += 1
    return sum_
def non_central_t_pdf(n, delta, t):
    if _isinf(n):
        norm = normal_distribution().init(delta, 1.0)
        return pdf_normal(norm, t)
    if t * t < 2.220446049250313e-16:
        return (tgamma_delta_ratio_2(n/2.0 + 0.5, 0.5) * _sqrt(n/3.141592653589793) * _exp((-delta * delta)/2.0))/2.0
    if abs(_div(delta, 4.0 * n)) < 2.220446049250313e-16:
        return pdf_students_t(students_t_distribution().init(n), t - delta)
    a = (n + 1.0)/2.0
    x = _div(delta * delta * t * t, 2.0 * (t * t + n))
    summit = (_sqrt(x * (4.0 * a + x)) + x)/2.0
    if summit < 40.0:
        return non_central_t_pdf_hypergeometric(t, n, delta)
    if t < 0.0:
        t = -t
        delta = -delta
    x = _div(t * t, n + t * t)
    y = _div(n, n + t * t)
    a = 0.5
    b = n/2.0
    d2 = delta * delta
    dt = _div(n * t, n * n + 2.0 * n * t * t + t * t * t * t)
    result = non_central_beta_pdf(a, b, d2, x, y)
    tol = 1.4901161193847656e-08 * result
    result = non_central_t2_pdf(n, delta, x, y, result)
    result *= dt
    if result <= tol:
        if delta < 0.0:
            delta = -delta
            t = -t
        result = non_central_t_pdf_integral(t, n, delta)
    return result
def mean(v, delta):
    if _isinf(v):
        return delta
    if v > 4503599627370496.0:
        return delta
    return delta * _sqrt(v/2.0) * tgamma_delta_ratio((v - 1.0) * 0.5, 0.5)
def variance(v, delta):
    if _isinf(v):
        return 1.0
    if delta == 0.0:
        return _div(v, v - 2.0)
    result = _div((delta * delta + 1.0) * v, v - 2.0)
    m = mean(v, delta)
    result -= m * m
    return result
def skewness(v, delta):
    if _isinf(v):
        return 0.0
    if delta == 0.0:
        return 0.0
    mean_v = mean(v, delta)
    l2 = delta * delta
    var = _div((l2 + 1.0) * v, v - 2.0) - mean_v * mean_v
    result = -2.0 * var
    result += _div(v * (l2 + 2.0 * v - 3.0), (v - 3.0) * (v - 2.0))
    result *= mean_v
    result = _div(result, _pow(var, 1.5))
    return result
def kurtosis_excess(v, delta):
    if _isinf(v):
        return 1.0
    if delta == 0.0:
        return 1.0
    mean_v = mean(v, delta)
    l2 = delta * delta
    var = _div((l2 + 1.0) * v, v - 2.0) - mean_v * mean_v
    result = -3.0 * var
    result += _div(v * (l2 * (v + 1.0) + 3.0 * (3.0 * v - 5.0)), (v - 3.0) * (v - 2.0))
    result *= -mean_v * mean_v
    result += _div(v * v * (l2 * l2 + 6.0 * l2 + 3.0), (v - 4.0) * (v - 2.0))
    result = _div(result, var * var)
    result -= 3.0
    return result
class non_central_t_distribution():
    def __init__(self):
        self.v = 0.0
        self.ncp = 0.0
    def init(self, v_, lambda_):
        self.v = v_
        self.ncp = lambda_
        function = 'boost::math::non_central_t_distribution<%1%>::non_central_t_distribution(%1%,%1%)'
        r = [0.0]
        check_df_gt0_to_inf(function, self.v, (r, 0))
        check_non_centrality(function, lambda_ * lambda_, (r, 0))
        return self
    def degrees_of_freedom(self):
        return self.v
    def non_centrality(self):
        return self.ncp
def range__non_central_t(_a):
    return [-1.7976931348623157e+308, 1.7976931348623157e+308]
def support_non_central_t(_a):
    return [-1.7976931348623157e+308, 1.7976931348623157e+308]
def mode_non_central_t(dist):
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df_gt0_to_inf(function_23(), v, (r, 0)) or not check_non_centrality(function_23(), l * l, (r, 0)):
        return r[0]
    m = 0.0 if v < 3.0 else mean(v, l)
    var = 1.0 if v < 4.0 else variance(v, l)
    return generic_find_mode_non_central_t(dist, m, function_23(), _sqrt(var))
def mean_non_central_t(dist):
    function = 'mean(const non_central_t_distribution<%1%>&)'
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0)):
        return r[0]
    if v <= 1.0:
        return _raise_domain_error(function, 'The non-central t distribution has no defined mean for degrees of freedom <= 1: got v=%1%.', v)
    return checked_narrowing_cast(mean(v, l), function)
def variance_non_central_t(dist):
    function = 'variance(const non_central_t_distribution<%1%>&)'
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0)):
        return r[0]
    if v <= 2.0:
        return _raise_domain_error(function, 'The non-central t distribution has no defined variance for degrees of freedom <= 2: got v=%1%.', v)
    return checked_narrowing_cast(variance(v, l), function)
def skewness_non_central_t(dist):
    function = 'skewness(const non_central_t_distribution<%1%>&)'
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0)):
        return r[0]
    if v <= 3.0:
        return _raise_domain_error(function, 'The non-central t distribution has no defined skewness for degrees of freedom <= 3: got v=%1%.', v)
    return checked_narrowing_cast(skewness(v, l), function)
def kurtosis_excess_non_central_t(dist):
    function = 'kurtosis_excess(const non_central_t_distribution<%1%>&)'
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0)):
        return r[0]
    if v <= 4.0:
        return _raise_domain_error(function, 'The non-central t distribution has no defined kurtosis for degrees of freedom <= 4: got v=%1%.', v)
    return checked_narrowing_cast(kurtosis_excess(v, l), function)
def kurtosis_non_central_t(dist):
    return kurtosis_excess_non_central_t(dist) + 3.0
def pdf_non_central_t(dist, t):
    function = 'pdf(non_central_t_distribution<%1%>, %1%)'
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0))) or not check_x_3(function, t, (r, 0)):
        return r[0]
    return checked_narrowing_cast(non_central_t_pdf(v, l, t), function)
def cdf_non_central_t(dist, x):
    function = 'boost::math::cdf(non_central_t_distribution<%1%>&, %1%)'
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0))) or not check_x_3(function, x, (r, 0)):
        return r[0]
    if _isinf(v):
        n = normal_distribution().init(l, 1.0)
        cdf_normal(n, x)
    if l == 0.0:
        return cdf_students_t(students_t_distribution().init(v), x)
    return checked_narrowing_cast(non_central_t_cdf(v, l, x, False), function)
def cdf_non_central_t_complement(c):
    function = 'boost::math::cdf(const complement(non_central_t_distribution<%1%>&), %1%)'
    dist = c.dist
    x = c.param
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    r = [0.0]
    if (not check_df_gt0_to_inf(function, v, (r, 0)) or not check_non_centrality(function, l * l, (r, 0))) or not check_x_3(function, x, (r, 0)):
        return r[0]
    if _isinf(v):
        n = normal_distribution().init(l, 1.0)
        return cdf_normal_complement(complement(n, x))
    if l == 0.0:
        return cdf_students_t_complement(complement(students_t_distribution().init(v), x))
    return checked_narrowing_cast(non_central_t_cdf(v, l, x, True), function)
def quantile_non_central_t(dist, p):
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    return non_central_t_quantile(function_21(), v, l, p, 1.0 - p)
def quantile_non_central_t_complement(c):
    dist = c.dist
    q = c.param
    v = dist.degrees_of_freedom()
    l = dist.non_centrality()
    return non_central_t_quantile(function_22(), v, l, 1.0 - q, q)

# names of other modules; imported last because the modules refer to each other
from ..distributions.complement import complement
from ..distributions.detail.common_error_handling import check_df_gt0_to_inf, check_non_centrality, check_probability, check_x_3
from ..distributions.detail.generic_mode import generic_find_mode_non_central_t
from ..distributions.detail.generic_quantile import generic_quantile_non_central_t
from ..distributions.non_central_beta import non_central_beta_p, non_central_beta_pdf, non_central_beta_q
from ..distributions.normal import cdf_normal, cdf_normal_complement, normal_distribution, pdf_normal, quantile_normal, quantile_normal_complement
from ..distributions.students_t import cdf_students_t, cdf_students_t_complement, pdf_students_t, students_t_distribution
from ..policies.error_handling import checked_narrowing_cast
from ..quadrature.exp_sinh import exp_sinh
from ..quadrature.gauss_kronrod import gauss_kronrod_integrate
from ..quadrature.tanh_sinh import tanh_sinh
from ..special_functions.beta import ibeta_derivative, ibeta_imp
from ..special_functions.detail.hypergeometric_series import hypergeometric_1F1_generic_series
from ..special_functions.erf import erfc
from ..special_functions.gamma import gamma_p_derivative, tgamma_5, tgamma_delta_ratio, tgamma_delta_ratio_2
from ..special_functions.log1p import log1p, log1pmx
from ..special_functions.pow import pow__23
from ..special_functions.trunc import lltrunc_3
from ..tools.precision import log_max_value
