"""von_mises

Copyright John Maddock 2006, 2007.
Copyright Paul A. Bristow 2006, 2007.
Copyright Philipp C. J. Muenster, 2020.
Copyright Matt Borland, 2022.

Translated from boost/math/distributions/von_mises.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isfinite

_function_31 = None
def function_31():
    global _function_31
    if _function_31 is None:
        _function_31 = 'boost::math::pdf(const von_mises_distribution<%1%>&, %1%)'
    return _function_31
_function_32 = None
def function_32():
    global _function_32
    if _function_32 is None:
        _function_32 = 'boost::math::cdf(const von_mises_distribution<%1%>&, %1%)'
    return _function_32
_function_33 = None
def function_33():
    global _function_33
    if _function_33 is None:
        _function_33 = 'boost::math::cdf(const complement(von_mises_distribution<%1%>&), %1%)'
    return _function_33
_function_34 = None
def function_34():
    global _function_34
    if _function_34 is None:
        _function_34 = 'boost::math::quantile(const von_mises_distribution<%1%>&, %1%)'
    return _function_34
_function_35 = None
def function_35():
    global _function_35
    if _function_35 is None:
        _function_35 = 'boost::math::quantile(const complement(von_mises_distribution<%1%>&), %1%)'
    return _function_35
def check_von_mises_concentration(function, concentration, result):
    if not _isfinite(concentration) or concentration < 0.0:
        result[0][result[1]] = _raise_domain_error(function, 'Concentration parameter is %1%, but must be finite and >= 0!', concentration)
        return False
    return True
def check_von_mises(function, mean, concentration, result):
    return check_location(function, mean, result) and check_von_mises_concentration(function, concentration, result)
class von_mises_distribution():
    def __init__(self):
        self.m_mean = 0.0
        self.m_concentration = 0.0
    def init(self, l_mean, concentration):
        self.m_mean = l_mean
        self.m_concentration = concentration
        result = [0.0]
        check_von_mises('boost::math::von_mises_distribution<%1%>::von_mises_distribution', l_mean, concentration, (result, 0))
        return self
    def mean(self):
        return self.m_mean
    def concentration(self):
        return self.m_concentration
def support_von_mises(dist):
    pi = 3.141592653589793
    return [dist.mean() - 3.141592653589793, dist.mean() + 3.141592653589793]
def von_mises_scaled_i0(k):
    if k < log_max_value():
        return cyl_bessel_i_2(0, k) * _exp(-k)
    term = 1.0
    sum_ = 1.0
    j = 1
    while term > 2.220446049250313e-16 * sum_:
        term *= _div(float(((2 * j - 1) & 0xffffffff) * ((2 * j - 1) & 0xffffffff)), float(8 * j) * k)
        sum_ += term
        j += 1
    return _div(sum_, _sqrt(6.283185307179586 * k))
def von_mises_moments(k, circular_variance, log_two_pi_scaled_i0):
    eps = 2.220446049250313e-16
    asymptotic_limit = 36.7368005696771
    if k >= 36.7368005696771:
        t0 = 1.0
        t1 = 1.0
        sum0 = 1.0
        sumd = 0.0
        j = 1
        while True:
            t0 *= _div(float(((2 * j - 1) & 0xffffffff) * ((2 * j - 1) & 0xffffffff)), float(8 * j) * k)
            t1 *= _div((float(2 * j) - 3.0) * float(2 * j + 1), float(8 * j) * k)
            sum0 += t0
            sumd += t0 - t1
            if t0 - t1 <= 2.220446049250313e-16 * sumd:
                break
            j += 1
        circular_variance[0][circular_variance[1]] = _div(sumd, sum0)
        log_two_pi_scaled_i0[0][log_two_pi_scaled_i0[1]] = _log(sum0 * _sqrt(_div(6.283185307179586, k)))
        return
    tol = _sqrt(2.220446049250313e-16)
    f_end = _exp(-2.0 * k)
    sum0_2 = (1.0 + f_end)/2.0
    sumd2 = f_end
    n = 1
    for level in range(30):
        mid0 = 0.0
        midd = 0.0
        j2 = 1
        while j2 < 2 * n:
            s = _sin(_div(3.141592653589793 * float(j2), float(4 * n)))
            g = 2.0 * s * s
            f = _exp(-k * g)
            mid0 += f
            midd += f * g
            j2 = j2 + 2
        converged = (level > 1 and abs(mid0 - sum0_2) <= tol * sum0_2) and abs(midd - sumd2) <= tol * sumd2
        sum0_2 += mid0
        sumd2 += midd
        n = n * 2
        if converged:
            break
    circular_variance[0][circular_variance[1]] = _div(sumd2, sum0_2)
    log_two_pi_scaled_i0[0][log_two_pi_scaled_i0[1]] = _log(_div(6.283185307179586 * sum0_2, float(n)))
def von_mises_integrate(f, width):
    return gauss_integrate_12(f, 0.0, width, None)
def von_mises_cutoff():
    l0 = 1.0 - _log(2.220446049250313e-16)
    return l0 + _log(l0)
def von_mises_cdf_left(k, a, s0):
    pi = 3.141592653589793
    if a >= 3.141592653589793:
        return 0.0
    if k == 0.0:
        return (3.141592653589793 - a)/6.283185307179586
    sin_half_a = _sin(a/2.0)
    s2 = sin_half_a * sin_half_a + _div(von_mises_cutoff(), 2.0 * k)
    width = (3.141592653589793 if s2 >= 1.0 else 2.0 * _asin(_sqrt(s2))) - a
    integrand = (lambda s: _exp(-2.0 * k * _sin(a + s/2.0) * _sin(s/2.0)))
    return _div(_exp(-2.0 * k * sin_half_a * sin_half_a) * von_mises_integrate(integrand, width), 6.283185307179586 * s0)
def von_mises_cdf_centre(k, a, s0):
    width = a
    if k > 0.0:
        s2 = _div(von_mises_cutoff(), 2.0 * k)
        if s2 < 1.0:
            width = min(a, 2.0 * _asin(_sqrt(s2)))
    def f1(t):
        s = _sin(t/2.0)
        return _exp(-2.0 * k * s * s)
    integrand = f1
    return _div(von_mises_integrate(integrand, width), 6.283185307179586 * s0)
def von_mises_pdf_imp(k, u, s0):
    s = _sin(u/2.0)
    return _div(_exp(-2.0 * k * s * s), 6.283185307179586 * s0)
def von_mises_quantile_left(k, p):
    pi = 3.141592653589793
    if p <= 0.0:
        return -3.141592653589793
    s0 = von_mises_scaled_i0(k)
    max_iter = [200]
    digits = 53
    result = 0.0
    if p >= 0.25:
        q = 0.5 - p
        if q == 0.0:
            return 0.0
        guess = 0.0
        if k < 1.0:
            guess = 6.283185307179586 * q
        else:
            z = _div(1.4142135623730951 * erf_inv(2.0 * q), 2.0 * _sqrt(k))
            guess = 1.5707963267948966 if z >= 1.0 else 2.0 * _asin(z)
        f = (lambda a: [von_mises_cdf_centre(k, a, s0) - q, von_mises_pdf_imp(k, a, s0)])
        result = -newton_raphson_iterate(f, guess, 0.0, 3.141592653589793, 53, (max_iter, 0))
    else:
        guess2 = 0.0
        if k < 1.0:
            guess2 = (2.0 * p - 1.0) * 3.141592653589793
        else:
            z2 = _div(-1.4142135623730951 * erfc_inv(2.0 * p), 2.0 * _sqrt(k))
            guess2 = -1.5707963267948966 if z2 <= -1.0 else 2.0 * _asin(z2)
        f2 = (lambda u: [von_mises_cdf_left(k, -u, s0) - p, von_mises_pdf_imp(k, u, s0)])
        result = newton_raphson_iterate(f2, guess2, -3.141592653589793, 0.0, 53, (max_iter, 0))
    if max_iter[0] >= 200:
        return _raise_evaluation_error(function_34(), 'Unable to locate solution in a reasonable time: either there is no answer to quantile or the answer is infinite.  Current best guess is %1%', result)
    return result
def pdf_von_mises(dist, x):
    k = dist.concentration()
    mean = dist.mean()
    result = [0.0]
    if not check_von_mises(function_31(), mean, k, (result, 0)) or not check_x_3(function_31(), x, (result, 0)):
        return result[0]
    u = x - mean
    if abs(u) > 3.141592653589793:
        return 0.0
    return von_mises_pdf_imp(k, u, von_mises_scaled_i0(k))
def cdf_von_mises(dist, x):
    k = dist.concentration()
    mean = dist.mean()
    result = [0.0]
    if not check_von_mises(function_32(), mean, k, (result, 0)) or not check_x_3(function_32(), x, (result, 0)):
        return result[0]
    u = x - mean
    s0 = von_mises_scaled_i0(k)
    return von_mises_cdf_left(k, -u, s0) if u <= 0.0 else 1.0 - von_mises_cdf_left(k, u, s0)
def cdf_von_mises_complement(c):
    k = c.dist.concentration()
    mean = c.dist.mean()
    x = c.param
    result = [0.0]
    if not check_von_mises(function_33(), mean, k, (result, 0)) or not check_x_3(function_33(), x, (result, 0)):
        return result[0]
    u = x - mean
    s0 = von_mises_scaled_i0(k)
    return von_mises_cdf_left(k, u, s0) if u >= 0.0 else 1.0 - von_mises_cdf_left(k, -u, s0)
def quantile_von_mises(dist, p):
    k = dist.concentration()
    mean = dist.mean()
    result = [0.0]
    if not check_von_mises(function_34(), mean, k, (result, 0)) or not check_probability(function_34(), p, (result, 0)):
        return result[0]
    return mean + von_mises_quantile_left(k, p) if p <= 0.5 else mean - von_mises_quantile_left(k, 1.0 - p)
def quantile_von_mises_complement(c):
    k = c.dist.concentration()
    mean = c.dist.mean()
    q = c.param
    result = [0.0]
    if not check_von_mises(function_35(), mean, k, (result, 0)) or not check_probability(function_35(), q, (result, 0)):
        return result[0]
    return mean - von_mises_quantile_left(k, q) if q <= 0.5 else mean + von_mises_quantile_left(k, 1.0 - q)
def mean_von_mises(dist):
    return dist.mean()
def mode_von_mises(dist):
    return dist.mean()
def median_von_mises(dist):
    return dist.mean()
def variance_von_mises(dist):
    v = [0.0]
    log_two_pi_s0 = [0.0]
    von_mises_moments(dist.concentration(), (v, 0), (log_two_pi_s0, 0))
    return v[0]
def standard_deviation_von_mises(dist):
    if dist.concentration() == 0.0:
        return _raise_overflow_error('boost::math::standard_deviation(const von_mises_distribution<%1%>&)', 'The circular standard deviation is infinite when the concentration is zero.')
    v = [0.0]
    log_two_pi_s0 = [0.0]
    von_mises_moments(dist.concentration(), (v, 0), (log_two_pi_s0, 0))
    return _sqrt(-2.0 * log1p(-v[0]))
def skewness_von_mises(_a):
    return 0.0

# names of other modules; imported last because the modules refer to each other
from ..distributions.detail.common_error_handling import check_location, check_probability, check_x_3
from ..quadrature.gauss import gauss_integrate_12
from ..special_functions.bessel import cyl_bessel_i_2
from ..special_functions.detail.erf_inv import erf_inv, erfc_inv
from ..special_functions.log1p import log1p
from ..tools.precision import log_max_value
from ..tools.roots import newton_raphson_iterate
