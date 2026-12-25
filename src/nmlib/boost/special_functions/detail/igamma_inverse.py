"""igamma_inverse

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/detail/igamma_inverse.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

a = [3.31125922108741, 11.6616720288968, 4.28342155967104, 0.213623493715853]
b = [1.0, 6.61053765625462, 6.40691597760039, 1.27364489782223, 0.03611708101884203]
def find_inverse_s(p, q):
    t = 0.0
    if p < 0.5:
        t = _sqrt(-2.0 * _log(p))
    else:
        t = _sqrt(-2.0 * _log(q))
    s = t - _div(evaluate_polynomial_17(a, t), evaluate_polynomial_3(b, t))
    if p < 0.5:
        s = -s
    return s
def didonato_SN(a, x, N, tolerance):
    sum_ = 1.0
    if N >= 1:
        partial = _div(x, a + 1.0)
        sum_ += partial
        for i in range(2, N + 1):
            partial *= _div(x, a + float(i))
            sum_ += partial
            if partial < tolerance:
                break
    return sum_
def find_inverse_gamma(a, p, q, p_has_10_digits):
    result = 0.0
    p_has_10_digits[0][p_has_10_digits[1]] = False
    if a == 1.0:
        result = -_log(q)
    elif a < 1.0:
        g = tgamma_5(a)
        b = q * g
        if b > 0.6 or (b >= 0.45 and a >= 0.3):
            u = 0.0
            if b * q > 1e-08 and q > 1e-05:
                u = _pow(p * g * a, _div(1.0, a))
            else:
                u = _exp(_div(-q, a) - 0.5772156649015329)
            result = _div(u, 1.0 - _div(u, a + 1.0))
        elif a < 0.3 and b >= 0.35:
            t = _exp(-0.5772156649015329 - b)
            u2 = t * _exp(t)
            result = t * _exp(u2)
        elif b > 0.15 or a >= 0.3:
            y = -_log(b)
            u3 = y - (1.0 - a) * _log(y)
            result = y - (1.0 - a) * _log(u3) - _log(1.0 + _div(1.0 - a, 1.0 + u3))
        elif b > 0.1:
            y2 = -_log(b)
            u4 = y2 - (1.0 - a) * _log(y2)
            result = y2 - (1.0 - a) * _log(u4) - _log(_div(u4 * u4 + 2.0 * (3.0 - a) * u4 + (2.0 - a) * (3.0 - a), u4 * u4 + (5.0 - a) * u4 + 2.0))
        else:
            y3 = -_log(b)
            c1 = (a - 1.0) * _log(y3)
            c1_2 = c1 * c1
            c1_3 = c1_2 * c1
            c1_4 = c1_2 * c1_2
            a_2 = a * a
            a_3 = a_2 * a
            c2 = (a - 1.0) * (1.0 + c1)
            c3 = (a - 1.0) * (-(c1_2/2.0) + (a - 2.0) * c1 + (3.0 * a - 5.0)/2.0)
            c4 = (a - 1.0) * (c1_3/3.0 - ((3.0 * a - 5.0) * c1_2)/2.0 + (a_2 - 6.0 * a + 7.0) * c1 + (11.0 * a_2 - 46.0 * a + 47.0)/6.0)
            c5 = (a - 1.0) * (-(c1_4/4.0) + ((11.0 * a - 17.0) * c1_3)/6.0 + (-3.0 * a_2 + 13.0 * a - 13.0) * c1_2 + ((2.0 * a_3 - 25.0 * a_2 + 72.0 * a - 61.0) * c1)/2.0 + (25.0 * a_3 - 195.0 * a_2 + 477.0 * a - 379.0)/12.0)
            y_2 = y3 * y3
            y_3 = y_2 * y3
            y_4 = y_2 * y_2
            result = y3 + c1 + _div(c2, y3) + _div(c3, y_2) + _div(c4, y_3) + _div(c5, y_4)
            if b < 1.0000000031710769e-28:
                p_has_10_digits[0][p_has_10_digits[1]] = True
    else:
        s = find_inverse_s(p, q)
        s_2 = s * s
        s_3 = s_2 * s
        s_4 = s_2 * s_2
        s_5 = s_4 * s
        ra = _sqrt(a)
        w = a + s * ra + (s * s - 1.0)/3.0
        w += _div(s_3 - 7.0 * s, 36.0 * ra)
        w -= _div(3.0 * s_4 + 7.0 * s_2 - 16.0, 810.0 * a)
        w += _div(9.0 * s_5 + 256.0 * s_3 - 433.0 * s, 38880.0 * a * ra)
        if a >= 500.0 and abs(1.0 - _div(w, a)) < 1e-06:
            result = w
            p_has_10_digits[0][p_has_10_digits[1]] = True
        elif p > 0.5:
            if w < 3.0 * a:
                result = w
            else:
                D = max(2.0, a * (a - 1.0))
                lg = lgamma_4(a)
                lb = _log(q) + lg
                if lb < -D * 2.3:
                    y4 = -lb
                    c1_5 = (a - 1.0) * _log(y4)
                    c1_2_2 = c1_5 * c1_5
                    c1_3_2 = c1_2_2 * c1_5
                    c1_4_2 = c1_2_2 * c1_2_2
                    a_2_2 = a * a
                    a_3_2 = a_2_2 * a
                    c2_2 = (a - 1.0) * (1.0 + c1_5)
                    c3_2 = (a - 1.0) * (-(c1_2_2/2.0) + (a - 2.0) * c1_5 + (3.0 * a - 5.0)/2.0)
                    c4_2 = (a - 1.0) * (c1_3_2/3.0 - ((3.0 * a - 5.0) * c1_2_2)/2.0 + (a_2_2 - 6.0 * a + 7.0) * c1_5 + (11.0 * a_2_2 - 46.0 * a + 47.0)/6.0)
                    c5_2 = (a - 1.0) * (-(c1_4_2/4.0) + ((11.0 * a - 17.0) * c1_3_2)/6.0 + (-3.0 * a_2_2 + 13.0 * a - 13.0) * c1_2_2 + ((2.0 * a_3_2 - 25.0 * a_2_2 + 72.0 * a - 61.0) * c1_5)/2.0 + (25.0 * a_3_2 - 195.0 * a_2_2 + 477.0 * a - 379.0)/12.0)
                    y_2_2 = y4 * y4
                    y_3_2 = y_2_2 * y4
                    y_4_2 = y_2_2 * y_2_2
                    result = y4 + c1_5 + _div(c2_2, y4) + _div(c3_2, y_2_2) + _div(c4_2, y_3_2) + _div(c5_2, y_4_2)
                else:
                    u5 = -lb + (a - 1.0) * _log(w) - _log(1.0 + _div(1.0 - a, 1.0 + w))
                    result = -lb + (a - 1.0) * _log(u5) - _log(1.0 + _div(1.0 - a, 1.0 + u5))
        else:
            z = w
            ap1 = a + 1.0
            ap2 = a + 2.0
            if w < 0.15000000596046448 * ap1:
                v = _log(p) + lgamma_4(ap1)
                z = _exp(_div(v + w, a))
                s = log1p(_div(z, ap1) * (1.0 + _div(z, ap2)))
                z = _exp(_div(v + z - s, a))
                s = log1p(_div(z, ap1) * (1.0 + _div(z, ap2)))
                z = _exp(_div(v + z - s, a))
                s = log1p(_div(z, ap1) * (1.0 + _div(z, ap2) * (1.0 + _div(z, a + 3.0))))
                z = _exp(_div(v + z - s, a))
            if z <= 0.01 * ap1 or z > 0.7 * ap1:
                result = z
                if z <= 0.002 * ap1:
                    p_has_10_digits[0][p_has_10_digits[1]] = True
            else:
                ls = _log(didonato_SN(a, z, 100, 0.0001))
                v2 = _log(p) + lgamma_4(ap1)
                z = _exp(_div(v2 + z - ls, a))
                result = z * (1.0 - _div(a * _log(z) - z - v2 + ls, a - z))
    return result
class gamma_p_inverse_func():
    def __init__(self, a_, p_, inv):
        self.a = a_
        self.p = p_
        self.invert = inv
        if self.p > 0.9:
            self.p = 1.0 - self.p
            self.invert = not self.invert
    def __call__(self, x):
        f = 0.0
        f1 = 0.0
        ft = [0.0]
        f = gamma_incomplete_imp(self.a, x, True, self.invert, (ft, 0))
        f1 = ft[0]
        f2 = 0.0
        div = _div(self.a - x - 1.0, x)
        f2 = f1
        if abs(div) > 1.0:
            if _div(1.7976931348623157e+308, abs(div)) < f2:
                f2 = -8.988465674311579e+307
            else:
                f2 *= div
        else:
            f2 *= div
        if self.invert:
            f1 = -f1
            f2 = -f2
        return [f - self.p, f1, f2]
def gamma_p_inv_imp(a, p):
    function = 'boost::math::gamma_p_inv<%1%>(%1%, %1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'Argument a in the incomplete gamma function inverse must be >= 0 (got a=%1%).', a)
    if p < 0.0 or p > 1.0:
        return _raise_domain_error(function, 'Probability must be in the range [0,1] in the incomplete gamma function inverse (got p=%1%).', p)
    if p == 1.0:
        return _raise_overflow_error(function, None)
    if p == 0.0:
        return 0.0
    has_10_digits = [False]
    guess = find_inverse_gamma(a, p, 1.0 - p, (has_10_digits, 0))
    lower = 2.2250738585072014e-308
    if guess <= lower:
        guess = 2.2250738585072014e-308
    if guess < _sqrt(lower) and gamma_p(a, lower) >= p:
        return 0.0
    digits = 53
    if digits < 30:
        digits = digits * 2
        digits = digits//3
    else:
        digits = digits//2
        digits = (digits - 1) & 0xffffffff
    if a < 0.125 and abs(gamma_p_derivative(a, guess)) > _div(1.0, _sqrt(2.220446049250313e-16)):
        digits = 51
    max_iter = [200]
    guess = halley_iterate_2(gamma_p_inverse_func(a, p, False), guess, lower, 1.7976931348623157e+308, _s32(digits), (max_iter, 0))
    check_root_iterations(function, max_iter[0])
    if guess == lower:
        guess = 0.0
    return guess
def gamma_q_inv_imp(a, q):
    function = 'boost::math::gamma_q_inv<%1%>(%1%, %1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'Argument a in the incomplete gamma function inverse must be >= 0 (got a=%1%).', a)
    if q < 0.0 or q > 1.0:
        return _raise_domain_error(function, 'Probability must be in the range [0,1] in the incomplete gamma function inverse (got q=%1%).', q)
    if q == 0.0:
        return _raise_overflow_error(function, None)
    if q == 1.0:
        return 0.0
    has_10_digits = [False]
    guess = find_inverse_gamma(a, 1.0 - q, q, (has_10_digits, 0))
    lower = 2.2250738585072014e-308
    if guess <= lower:
        guess = 2.2250738585072014e-308
    if guess < _sqrt(lower) and gamma_q(a, lower) <= q:
        return 0.0
    digits = 53
    if digits < 30:
        digits = digits * 2
        digits = digits//3
    else:
        digits = digits//2
        digits = (digits - 1) & 0xffffffff
    if a < 0.125 and abs(gamma_p_derivative(a, guess)) > _div(1.0, _sqrt(2.220446049250313e-16)):
        digits = 53
    max_iter = [200]
    guess = halley_iterate_2(gamma_p_inverse_func(a, q, True), guess, lower, 1.7976931348623157e+308, _s32(digits), (max_iter, 0))
    check_root_iterations(function, max_iter[0])
    if guess == lower:
        guess = 0.0
    return guess
def gamma_p_inv(a, p):
    return gamma_p_inv_imp(a, p)
def gamma_q_inv(a, p):
    return gamma_q_inv_imp(a, p)
def gamma_p_inv_2(a, p):
    return gamma_p_inv(a, p)
def gamma_q_inv_2(a, p):
    return gamma_q_inv(a, p)

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_root_iterations
from ...special_functions.gamma import gamma_incomplete_imp, gamma_p, gamma_p_derivative, gamma_q, lgamma_4, tgamma_5
from ...special_functions.log1p import log1p
from ...tools.rational import evaluate_polynomial_17, evaluate_polynomial_3
from ...tools.roots import halley_iterate_2
