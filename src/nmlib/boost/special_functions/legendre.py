"""legendre

(C) Copyright John Maddock 2006.

Translated from boost/math/special_functions/legendre.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

_function_73 = None
def function_73():
    global _function_73
    if _function_73 is None:
        _function_73 = 'boost::math::legendre_p<%1%>(unsigned, %1%)'
    return _function_73
_function_74 = None
def function_74():
    global _function_74
    if _function_74 is None:
        _function_74 = 'boost::math::legendre_p_prime<%1%>(unsigned, %1%)'
    return _function_74
_function_75 = None
def function_75():
    global _function_75
    if _function_75 is None:
        _function_75 = 'boost::math::legrendre_p_prime<%1%>(unsigned, %1%)'
    return _function_75
_function_76 = None
def function_76():
    global _function_76
    if _function_76 is None:
        _function_76 = 'boost::math::legrendre_p<%1%>(unsigned, %1%)'
    return _function_76
def legendre_next(l, x, Pl, Plm1):
    return _div(float(2 * l + 1) * x * Pl - float(l) * Plm1, float(l + 1))
def legendre_imp(l, x, second):
    if x < -1.0 or x > 1.0:
        return _raise_domain_error(function_76(), 'The Legendre Polynomial is defined for -1 <= x <= 1, but got x = %1%.', x)
    p0 = 0.0
    p1 = 0.0
    if second:
        p0 = (log1p(x) - log1p(-x))/2.0
        p1 = x * p0 - 1.0
    else:
        p0 = 1.0
        p1 = x
    if l == 0:
        return p0
    n = 1
    while n < l:
        p0, p1 = p1, p0
        p1 = legendre_next(n, x, p0, p1)
        n += 1
    return p1
def legendre_p_prime_imp(l, x, Pn):
    if x < -1.0 or x > 1.0:
        return _raise_domain_error(function_75(), 'The Legendre Polynomial is defined for -1 <= x <= 1, but got x = %1%.', x)
    if l == 0:
        return 0.0
    p0 = 1.0
    p1 = x
    p_prime = 0.0
    odd = l & 1 == 1
    if odd:
        p_prime = p0
    else:
        p_prime = 3.0 * p1
    n = 1
    while n < (l - 1) & 0xffffffff:
        p0, p1 = p1, p0
        p1 = legendre_next(n, x, p0, p1)
        n += 1
        if odd:
            p_prime += float(2 * n + 1) * p1
            odd = False
        else:
            odd = True
    if Pn is not None:
        p0, p1 = p1, p0
        Pn[0][Pn[1]] = legendre_next(n, x, p0, p1)
    return p_prime
class legendre_p_zero_func():
    _shared = ('pol',)
    def __init__(self, n_):
        self.n = n_
    def __call__(self, x):
        Pn = [0.0]
        Pn_prime = legendre_p_prime_imp(self.n & 0xffffffff, x, (Pn, 0))
        return [Pn[0], Pn_prime]
def legendre_p_zeros_imp(n):
    zeros = []
    if n == 0:
        return zeros
    k = 0
    if (n & 1) != 0:
        _resize(zeros, (_idiv(n - 1, 2) + 1) & 0xffffffffffffffff, lambda: _nan)
        zeros[0] = 0.0
        k = 1
    else:
        _resize(zeros, _idiv(n, 2) & 0xffffffffffffffff, lambda: _nan)
        k = 0
    half_n = _ceil(float(n) * 0.5)
    while k < _s32(len(zeros)):
        theta_nk = _div((half_n - 0.25 - float(k)) * 3.141592653589793, float(n) + 0.5)
        lower_bound = _cos(_div((half_n - float(k)) * 3.141592653589793, float(n + 1)))
        cos_nk = _cos(theta_nk)
        upper_bound = cos_nk
        inv_n_sq = _div(1.0, float(n * n))
        sin_nk = _sin(theta_nk)
        x_nk_guess = (1.0 - inv_n_sq/8.0 + _div(inv_n_sq, float(8 * n)) - (inv_n_sq * inv_n_sq)/384.0 * (39.0 - _div(28.0, sin_nk * sin_nk))) * cos_nk
        number_of_iterations = [200]
        f = legendre_p_zero_func(n)
        x_nk = newton_raphson_iterate_11(_cp(f), x_nk_guess, lower_bound, upper_bound, 53, (number_of_iterations, 0))
        if number_of_iterations[0] >= 200:
            _raise_evaluation_error('legendre_p_zeros<%1%>', 'Unable to locate solution in a reasonable time: either there is no answer or the answer is infinite.  Current best guess is %1%', x_nk)
        zeros[k] = x_nk
        k += 1
    return zeros
def legendre_p(l, x):
    if l < 0:
        return checked_narrowing_cast(legendre_imp((-l - 1) & 0xffffffff, x, False), function_73())
    return checked_narrowing_cast(legendre_imp(l & 0xffffffff, x, False), function_73())
def legendre_p_prime(l, x):
    if l < 0:
        return checked_narrowing_cast(legendre_p_prime_imp((-l - 1) & 0xffffffff, x, None), function_74())
    return checked_narrowing_cast(legendre_p_prime_imp(l & 0xffffffff, x, None), function_74())
def legendre_p_2(l, x):
    return legendre_p(l, x)
def legendre_p_prime_2(l, x):
    return legendre_p_prime(l, x)
def legendre_p_zeros(l):
    if l < 0:
        return legendre_p_zeros_imp(-l - 1)
    return legendre_p_zeros_imp(l)
def legendre_p_zeros_2(l):
    return legendre_p_zeros(l)
def legendre_q(l, x):
    return checked_narrowing_cast(legendre_imp(l, x, True), 'boost::math::legendre_q<%1%>(unsigned, %1%)')
def legendre_q_2(l, x):
    return legendre_q(l, x)
def legendre_next_2(l, m, x, Pl, Plm1):
    return _div(float(2 * l + 1) * x * Pl - float(l + m) * Plm1, float((l + 1 - m) & 0xffffffff))
def legendre_p_imp(l, m, x, sin_theta_power):
    if x < -1.0 or x > 1.0:
        return _raise_domain_error('boost::math::legendre_p<%1%>(int, int, %1%)', 'The associated Legendre Polynomial is defined for -1 <= x <= 1, but got x = %1%.', x)
    if l < 0:
        return legendre_p_imp(-l - 1, m, x, sin_theta_power)
    if l == 0 and m == -1:
        return _sqrt(_div(1.0 - x, 1.0 + x))
    if l == 1 and m == 0:
        return x
    if -m == l:
        return _div(_pow((1.0 - x * x)/4.0, float(l)/2.0), tgamma_5(float(l + 1)))
    if m < 0:
        sign = -1 if (m & 1) != 0 else 1
        return float(sign) * tgamma_ratio(float(l + m + 1), float(l + 1 - m)) * legendre_p_imp(l, -m, x, sin_theta_power)
    if m > l:
        return 0.0
    if m == 0:
        return legendre_p(l, x)
    p0 = double_factorial((2 * m - 1) & 0xffffffff) * sin_theta_power
    if (m & 1) != 0:
        p0 *= -1.0
    if m == l:
        return p0
    p1 = x * float(2 * m + 1) * p0
    n = m + 1
    while n < l:
        p0, p1 = p1, p0
        p1 = legendre_next_2(n & 0xffffffff, m & 0xffffffff, x, p0, p1)
        n += 1
    return p1
def legendre_p_imp_2(l, m, x):
    return legendre_p_imp(l, m, x, _pow(1.0 - x * x, float(abs(m))/2.0))
def legendre_p_3(l, m, x):
    return checked_narrowing_cast(legendre_p_imp_2(l, m, x), 'boost::math::legendre_p<%1%>(int, int, %1%)')
def legendre_p_4(l, m, x):
    return legendre_p_3(l, m, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import checked_narrowing_cast
from ..special_functions.factorials import double_factorial
from ..special_functions.gamma import tgamma_5, tgamma_ratio
from ..special_functions.log1p import log1p
from ..tools.roots import newton_raphson_iterate_11
