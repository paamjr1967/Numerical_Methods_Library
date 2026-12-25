"""hypergeometric_pdf

Copyright 2008 Gautam Sewani
Copyright 2008 John Maddock

Translated from boost/math/distributions/detail/hypergeometric_pdf.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def integer_power(x, ex):
    if ex < 0:
        return _div(1.0, integer_power(x, -ex))
    if ex == 0:
        return 1.0
    elif ex == 1:
        return x
    elif ex == 2:
        return x * x
    elif ex == 3:
        return x * x * x
    elif ex == 4:
        return pow__25(x)
    elif ex == 5:
        return pow__26(x)
    elif ex == 6:
        return pow__27(x)
    elif ex == 7:
        return pow__28(x)
    elif ex == 8:
        return pow__29(x)
    return _pow(x, ex)
class hypergeometric_pdf_prime_loop_result_entry():
    _shared = ('next',)
    def __init__(self):
        self.value = 0.0
        self.next = None
class hypergeometric_pdf_prime_loop_data():
    def __init__(self):
        self.x = 0
        self.r = 0
        self.n = 0
        self.N = 0
        self.prime_index = 0
        self.current_prime = 0
def hypergeometric_pdf_prime_loop_imp(data, result):
    while data.current_prime <= data.N:
        base = data.current_prime
        prime_powers = 0
        while base <= data.N:
            prime_powers = prime_powers + data.n//base
            prime_powers = prime_powers + data.r//base
            prime_powers = prime_powers + ((data.N - data.n) & 0xffffffffffffffff)//base
            prime_powers = prime_powers + ((data.N - data.r) & 0xffffffffffffffff)//base
            prime_powers = (prime_powers - data.N//base) & 0xffffffffffffffff
            prime_powers = (prime_powers - data.x//base) & 0xffffffffffffffff
            prime_powers = (prime_powers - ((data.n - data.x) & 0xffffffffffffffff)//base) & 0xffffffffffffffff
            prime_powers = (prime_powers - ((data.r - data.x) & 0xffffffffffffffff)//base) & 0xffffffffffffffff
            prime_powers = (prime_powers - ((((((data.N - data.n) & 0xffffffffffffffff) - data.r) & 0xffffffffffffffff) + data.x) & 0xffffffffffffffff)//base) & 0xffffffffffffffff
            base = base * data.current_prime
        if prime_powers != 0:
            p = integer_power(float(data.current_prime), _s32(prime_powers))
            if p > 1.0 and _div(1.7976931348623157e+308, p) < result.value:
                t = _agg(hypergeometric_pdf_prime_loop_result_entry(), ('value', 'next'), (p, ([result], 0),))
                data.current_prime = prime_2(_preinc((data.__dict__, 'prime_index'), 1) & 0xffffffff)
                return hypergeometric_pdf_prime_loop_imp(data, t)
            if p < 1.0 and _div(2.2250738585072014e-308, p) > result.value:
                t2 = _agg(hypergeometric_pdf_prime_loop_result_entry(), ('value', 'next'), (p, ([result], 0),))
                data.current_prime = prime_2(_preinc((data.__dict__, 'prime_index'), 1) & 0xffffffff)
                return hypergeometric_pdf_prime_loop_imp(data, t2)
            result.value *= p
        data.current_prime = prime_2(_preinc((data.__dict__, 'prime_index'), 1) & 0xffffffff)
    i = None
    j = None
    i = ([result], 0)
    while i is not None and i[0][i[1]].value < 1.0:
        i = i[0][i[1]].next
    j = ([result], 0)
    while j is not None and j[0][j[1]].value >= 1.0:
        j = j[0][j[1]].next
    prod = 1.0
    while i is not None or j is not None:
        while i is not None and (prod <= 1.0 or j is None):
            prod *= i[0][i[1]].value
            i = i[0][i[1]].next
            while i is not None and i[0][i[1]].value < 1.0:
                i = i[0][i[1]].next
        while j is not None and (prod >= 1.0 or i is None):
            prod *= j[0][j[1]].value
            j = j[0][j[1]].next
            while j is not None and j[0][j[1]].value >= 1.0:
                j = j[0][j[1]].next
    return prod
def hypergeometric_pdf_prime_imp(x, r, n, N):
    result = _agg(hypergeometric_pdf_prime_loop_result_entry(), ('value', 'next'), (1.0, None,))
    data = _agg(hypergeometric_pdf_prime_loop_data(), ('x', 'r', 'n', 'N', 'prime_index', 'current_prime'), (x, r, n, N, 0, 2,))
    return hypergeometric_pdf_prime_loop_imp(data, result)
def hypergeometric_pdf_factorial_imp(x, r, n, N):
    result = unchecked_factorial(n & 0xffffffff)
    num = [unchecked_factorial(r & 0xffffffff), unchecked_factorial(((N - n) & 0xffffffffffffffff) & 0xffffffff), unchecked_factorial(((N - r) & 0xffffffffffffffff) & 0xffffffff)]
    denom = [unchecked_factorial(N & 0xffffffff), unchecked_factorial(x & 0xffffffff), unchecked_factorial(((n - x) & 0xffffffffffffffff) & 0xffffffff), unchecked_factorial(((r - x) & 0xffffffffffffffff) & 0xffffffff), unchecked_factorial(((((((N - n) & 0xffffffffffffffff) - r) & 0xffffffffffffffff) + x) & 0xffffffffffffffff) & 0xffffffff)]
    i = 0
    j = 0
    while i < 3 or j < 5:
        while j < 5 and (result >= 1.0 or i >= 3):
            result = _div(result, denom[j])
            j += 1
        while i < 3 and (result <= 1.0 or j >= 5):
            result *= num[i]
            i += 1
    return result
def hypergeometric_pdf_saddle_point_imp(x, r, n, N):
    if n > (N - n) & 0xffffffffffffffff:
        return hypergeometric_pdf_saddle_point_imp((r - x) & 0xffffffffffffffff, r, (N - n) & 0xffffffffffffffff, N)
    r_x = (r - x) & 0xffffffffffffffff
    n_x = (n - x) & 0xffffffffffffffff
    rest = (((((N - r) & 0xffffffffffffffff) - n) & 0xffffffffffffffff) + x) & 0xffffffffffffffff
    p = _div(float(n), float(N))
    q = _div(float((N - n) & 0xffffffffffffffff), float(N))
    if ((((x == 0 or r_x == 0) or n_x == 0) or rest == 0) or n == 0) or n == N:
        return _exp(log_binomial_pdf_saddle_point(float(x), float(r), p, q) + log_binomial_pdf_saddle_point(float(n_x), float((N - r) & 0xffffffffffffffff), p, q) - log_binomial_pdf_saddle_point(float(n), float(N), p, q))
    vN = float(N)
    vn = float(n)
    vm = float((N - n) & 0xffffffffffffffff)
    vr = float(r)
    vs = float((N - r) & 0xffffffffffffffff)
    vx = float(x)
    vr_x = float(r_x)
    vn_x = float(n_x)
    vrest = float(rest)
    lc = stirlerr(vr) - stirlerr(vx) - stirlerr(vr_x) + stirlerr(vs) - stirlerr(vn_x) - stirlerr(vrest) - stirlerr(vN) + stirlerr(vn) + stirlerr(vm) - bd0_ratio(vx, vr * vn, vN) - bd0_ratio(vr_x, vr * vm, vN) - bd0_ratio(vn_x, vs * vn, vN) - bd0_ratio(vrest, vs * vm, vN)
    prefactor = _sqrt((_div(vr, vx * vr_x) * _div(vs, vn_x * vrest) * _div(vn * vm, vN))/6.283185307179586)
    return _exp(lc) * prefactor
def hypergeometric_pdf(x, r, n, N):
    result = 0.0
    if N <= 170:
        result = hypergeometric_pdf_factorial_imp(x, r, n, N)
    elif N <= 104723 and False:
        result = hypergeometric_pdf_prime_imp(x, r, n, N)
    else:
        result = hypergeometric_pdf_saddle_point_imp(x, r, n, N)
        if result < 3.059023205018258e-07 and N <= 104723:
            result = hypergeometric_pdf_prime_imp(x, r, n, N)
    if result > 1.0:
        result = 1.0
    if result < 0.0:
        result = 0.0
    return checked_narrowing_cast(result, 'boost::math::hypergeometric_pdf<%1%>(%1%,%1%,%1%,%1%)')
def hypergeometric_pdf_noninteger(x, floor_x, r, n, N):
    vx = x
    k = float(floor_x)
    d = vx - k
    base = hypergeometric_pdf(floor_x, r, n, N)
    failures_left = float((((N + floor_x - r) & 0xffffffffffffffff) - n) & 0xffffffffffffffff)
    r_left = float((r - floor_x) & 0xffffffffffffffff)
    n_left = float((n - floor_x) & 0xffffffffffffffff)
    result = base * _div(tgamma_delta_ratio(k + 1.0, d), tgamma_delta_ratio(r_left + 1.0 - d, d)) * _div(tgamma_delta_ratio(failures_left + 1.0, d), tgamma_delta_ratio(n_left + 1.0 - d, d))
    return checked_narrowing_cast(result, 'boost::math::hypergeometric_pdf<%1%>(%1%,%1%,%1%,%1%)')

# names of other modules; imported last because the modules refer to each other
from ...distributions.detail.saddle_point import bd0_ratio, log_binomial_pdf_saddle_point, stirlerr
from ...policies.error_handling import checked_narrowing_cast
from ...special_functions.detail.unchecked_factorial import unchecked_factorial
from ...special_functions.gamma import tgamma_delta_ratio
from ...special_functions.pow import pow__25, pow__26, pow__27, pow__28, pow__29
from ...special_functions.prime import prime_2
