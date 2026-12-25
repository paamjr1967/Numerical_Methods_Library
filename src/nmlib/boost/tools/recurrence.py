"""recurrence

(C) Copyright Anton Bikineev 2014

Translated from boost/math/tools/recurrence.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

class function_ratio_from_backwards_recurrence_fraction():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class function_ratio_from_backwards_recurrence_fraction_2():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class function_ratio_from_backwards_recurrence_fraction_3():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class function_ratio_from_backwards_recurrence_fraction_4():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class function_ratio_from_backwards_recurrence_fraction_5():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class function_ratio_from_backwards_recurrence_fraction_6():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class function_ratio_from_backwards_recurrence_fraction_7():
    def __init__(self, r_):
        self.r = _cp(r_)
        self.k = 0
    def __call__(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.r(self.k)
        self.k += 1
        bn = _div(a, c)
        an = _div(b, c)
        return [-bn, an]
class recurrence_reverser():
    def __init__(self):
        self.r = hypergeometric_1F1_recurrence_b_coefficients()
    def init(self, r_):
        self.r = _cp(r_)
        return self
    def __call__(self, i):
        t = self.r(-i)
        t[0], t[2] = t[2], t[0]
        return t
class recurrence_reverser_2():
    def __init__(self):
        self.r = hypergeometric_1F1_recurrence_a_and_b_coefficients()
    def init(self, r_):
        self.r = _cp(r_)
        return self
    def __call__(self, i):
        t = self.r(-i)
        t[0], t[2] = t[2], t[0]
        return t
class recurrence_reverser_3():
    def __init__(self):
        self.r = recurrence_offsetter()
    def init(self, r_):
        self.r = _cp(r_)
        return self
    def __call__(self, i):
        t = self.r(-i)
        t[0], t[2] = t[2], t[0]
        return t
class recurrence_offsetter():
    def __init__(self):
        self.r = bessel_ik_recurrence()
        self.k = 0
    def init(self, rr, offset):
        self.r = _cp(rr)
        self.k = offset
        return self
    def __call__(self, i):
        return self.r(i + self.k)
class recurrence_offsetter_2():
    def __init__(self):
        self.r = bessel_jy_recurrence()
        self.k = 0
    def init(self, rr, offset):
        self.r = _cp(rr)
        self.k = offset
        return self
    def __call__(self, i):
        return self.r(i + self.k)
def function_ratio_from_backwards_recurrence(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction_2(r)
    return continued_fraction_a_2(f, factor, max_iter)
def function_ratio_from_backwards_recurrence_2(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction_3(r)
    return continued_fraction_a_3(f, factor, max_iter)
def function_ratio_from_backwards_recurrence_3(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction_5(r)
    return continued_fraction_a_5(f, factor, max_iter)
def function_ratio_from_backwards_recurrence_4(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction_6(r)
    return continued_fraction_a_6(f, factor, max_iter)
def function_ratio_from_forwards_recurrence(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction(recurrence_reverser().init(r))
    return continued_fraction_a(f, factor, max_iter)
def function_ratio_from_forwards_recurrence_2(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction_4(recurrence_reverser_2().init(r))
    return continued_fraction_a_4(f, factor, max_iter)
def function_ratio_from_forwards_recurrence_3(r, factor, max_iter):
    f = function_ratio_from_backwards_recurrence_fraction_7(recurrence_reverser_3().init(r))
    return continued_fraction_a_7(f, factor, max_iter)
def apply_recurrence_relation_forward(get_coefs, number_of_steps, first, second, log_scaling, previous):
    third = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(k)
        if log_scaling is not None and (((abs(1.7976931348623157e+308 * _div(c, a * 2048.0)) < abs(first) or abs(1.7976931348623157e+308 * _div(c, b * 2048.0)) < abs(second)) or abs(2.2250738585072014e-308 * _div(c * 2048.0, a)) > abs(first)) or abs(2.2250738585072014e-308 * _div(c * 2048.0, b)) > abs(second)):
            log_scale = lltrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        third = _div(a, -c) * first + _div(b, -c) * second
        first, second = second, first
        second, third = third, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
def apply_recurrence_relation_forward_2(get_coefs, number_of_steps, first, second, log_scaling, previous):
    third = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(k)
        if log_scaling is not None and (((abs(1.7976931348623157e+308 * _div(c, a * 2048.0)) < abs(first) or abs(1.7976931348623157e+308 * _div(c, b * 2048.0)) < abs(second)) or abs(2.2250738585072014e-308 * _div(c * 2048.0, a)) > abs(first)) or abs(2.2250738585072014e-308 * _div(c * 2048.0, b)) > abs(second)):
            log_scale = lltrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        third = _div(a, -c) * first + _div(b, -c) * second
        first, second = second, first
        second, third = third, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
def apply_recurrence_relation_forward_3(get_coefs, number_of_steps, first, second, log_scaling, previous):
    third = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(k)
        if log_scaling is not None and (((abs(1.7976931348623157e+308 * _div(c, a * 2048.0)) < abs(first) or abs(1.7976931348623157e+308 * _div(c, b * 2048.0)) < abs(second)) or abs(2.2250738585072014e-308 * _div(c * 2048.0, a)) > abs(first)) or abs(2.2250738585072014e-308 * _div(c * 2048.0, b)) > abs(second)):
            log_scale = lltrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        third = _div(a, -c) * first + _div(b, -c) * second
        first, second = second, first
        second, third = third, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
def apply_recurrence_relation_backward(get_coefs, number_of_steps, first, second, log_scaling, previous):
    next_ = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(-_s32(k))
        if (log_scaling is not None and second != 0.0) and (((abs((1.7976931348623157e+308 * _div(a, b))/2048.0) < abs(second) or abs((1.7976931348623157e+308 * _div(a, c))/2048.0) < abs(first)) or abs(2.2250738585072014e-308 * _div(a, b) * 2048.0) > abs(second)) or abs(2.2250738585072014e-308 * _div(a, c) * 2048.0) > abs(first)):
            log_scale = itrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        next_ = _div(b, -a) * second + _div(c, -a) * first
        first, second = second, first
        second, next_ = next_, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
def apply_recurrence_relation_backward_2(get_coefs, number_of_steps, first, second, log_scaling, previous):
    next_ = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(-_s32(k))
        if (log_scaling is not None and second != 0.0) and (((abs((1.7976931348623157e+308 * _div(a, b))/2048.0) < abs(second) or abs((1.7976931348623157e+308 * _div(a, c))/2048.0) < abs(first)) or abs(2.2250738585072014e-308 * _div(a, b) * 2048.0) > abs(second)) or abs(2.2250738585072014e-308 * _div(a, c) * 2048.0) > abs(first)):
            log_scale = itrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        next_ = _div(b, -a) * second + _div(c, -a) * first
        first, second = second, first
        second, next_ = next_, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
def apply_recurrence_relation_backward_3(get_coefs, number_of_steps, first, second, log_scaling, previous):
    next_ = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(-_s32(k))
        if (log_scaling is not None and second != 0.0) and (((abs((1.7976931348623157e+308 * _div(a, b))/2048.0) < abs(second) or abs((1.7976931348623157e+308 * _div(a, c))/2048.0) < abs(first)) or abs(2.2250738585072014e-308 * _div(a, b) * 2048.0) > abs(second)) or abs(2.2250738585072014e-308 * _div(a, c) * 2048.0) > abs(first)):
            log_scale = itrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        next_ = _div(b, -a) * second + _div(c, -a) * first
        first, second = second, first
        second, next_ = next_, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
def apply_recurrence_relation_backward_4(get_coefs, number_of_steps, first, second, log_scaling, previous):
    next_ = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    for k in range(number_of_steps):
        a, b, c = get_coefs(-_s32(k))
        if (log_scaling is not None and second != 0.0) and (((abs((1.7976931348623157e+308 * _div(a, b))/2048.0) < abs(second) or abs((1.7976931348623157e+308 * _div(a, c))/2048.0) < abs(first)) or abs(2.2250738585072014e-308 * _div(a, b) * 2048.0) > abs(second)) or abs(2.2250738585072014e-308 * _div(a, c) * 2048.0) > abs(first)):
            log_scale = itrunc_3(_log(abs(second)))
            scale = _exp(float(-log_scale))
            second *= scale
            first *= scale
            log_scaling[0][log_scaling[1]] += log_scale
        next_ = _div(b, -a) * second + _div(c, -a) * first
        first, second = second, first
        second, next_ = next_, second
    if previous is not None:
        previous[0][previous[1]] = first
    return second
class recurrence_offset():
    def __init__(self, k):
        self.value = k
class forward_recurrence_iterator():
    def __init__(self):
        self.f_n_minus_1 = 0.0
        self.f_n = 0.0
        self.coef = bessel_ik_recurrence()
        self.k = 0
    def init(self, r, f_n_):
        self.init_2(r, f_n_, recurrence_offset(0))
        return self
    def init_2(self, r, f_n_, k0):
        self.f_n = f_n_
        self.coef = _cp(r)
        self.k = k0.value
        self.f_n_minus_1 = 0.0
        max_iter = [1000000]
        self.f_n_minus_1 = f_n_ * function_ratio_from_forwards_recurrence_3(recurrence_offsetter().init(r, self.k - 1), 4.440892098500626e-16, (max_iter, 0))
        check_series_iterations('forward_recurrence_iterator<>::forward_recurrence_iterator', max_iter[0])
        return self
    def op_inc(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.coef(self.k)
        f_n_plus_1 = _div(a * self.f_n_minus_1, -c) + _div(b * self.f_n, -c)
        self.f_n_minus_1, self.f_n = self.f_n, self.f_n_minus_1
        self.f_n, f_n_plus_1 = f_n_plus_1, self.f_n
        self.k += 1
        return self
    def op_mul(self):
        return self.f_n
class backward_recurrence_iterator():
    def __init__(self):
        self.f_n_plus_1 = 0.0
        self.f_n = 0.0
        self.coef = bessel_ik_recurrence()
        self.k = 0
    def init(self, r, f_n_plus_1_, f_n_):
        self.f_n_plus_1 = f_n_plus_1_
        self.f_n = f_n_
        self.coef = _cp(r)
        self.k = 0
        return self
    def init_2(self, r, f_n_):
        self.init_4(r, f_n_, recurrence_offset(0))
        return self
    def init_3(self, r, f_n_plus_1_, f_n_, k0):
        self.f_n_plus_1 = f_n_plus_1_
        self.f_n = f_n_
        self.coef = _cp(r)
        self.k = k0.value
        return self
    def init_4(self, r, f_n_, k0):
        self.f_n = f_n_
        self.coef = _cp(r)
        self.k = k0.value
        self.f_n_plus_1 = 0.0
        max_iter = [1000000]
        self.f_n_plus_1 = f_n_ * function_ratio_from_backwards_recurrence_3(recurrence_offsetter().init(r, self.k + 1), 4.440892098500626e-16, (max_iter, 0))
        check_series_iterations('backward_recurrence_iterator<>::backward_recurrence_iterator', max_iter[0])
        return self
    def op_inc(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.coef(self.k)
        f_n_minus_1 = _div(c * self.f_n_plus_1, -a) + _div(b * self.f_n, -a)
        self.f_n_plus_1, self.f_n = self.f_n, self.f_n_plus_1
        self.f_n, f_n_minus_1 = f_n_minus_1, self.f_n
        self.k -= 1
        return self
    def op_mul(self):
        return self.f_n
class backward_recurrence_iterator_2():
    def __init__(self):
        self.f_n_plus_1 = 0.0
        self.f_n = 0.0
        self.coef = bessel_jy_recurrence()
        self.k = 0
    def init(self, r, f_n_plus_1_, f_n_):
        self.f_n_plus_1 = f_n_plus_1_
        self.f_n = f_n_
        self.coef = _cp(r)
        self.k = 0
        return self
    def init_2(self, r, f_n_):
        self.init_3(r, f_n_, recurrence_offset(0))
        return self
    def init_3(self, r, f_n_, k0):
        self.f_n = f_n_
        self.coef = _cp(r)
        self.k = k0.value
        self.f_n_plus_1 = 0.0
        max_iter = [1000000]
        self.f_n_plus_1 = f_n_ * function_ratio_from_backwards_recurrence_4(recurrence_offsetter_2().init(r, self.k + 1), 4.440892098500626e-16, (max_iter, 0))
        check_series_iterations('backward_recurrence_iterator<>::backward_recurrence_iterator', max_iter[0])
        return self
    def op_inc(self):
        a = 0.0
        b = 0.0
        c = 0.0
        a, b, c = self.coef(self.k)
        f_n_minus_1 = _div(c * self.f_n_plus_1, -a) + _div(b * self.f_n, -a)
        self.f_n_plus_1, self.f_n = self.f_n, self.f_n_plus_1
        self.f_n, f_n_minus_1 = f_n_minus_1, self.f_n
        self.k -= 1
        return self
    def op_mul(self):
        return self.f_n

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations
from ..special_functions.bessel_iterators import bessel_ik_recurrence, bessel_jy_recurrence
from ..special_functions.detail.hypergeometric_1F1_recurrence import hypergeometric_1F1_recurrence_a_and_b_coefficients, hypergeometric_1F1_recurrence_b_coefficients
from ..special_functions.trunc import itrunc_3, lltrunc_3
from ..tools.fraction import continued_fraction_a, continued_fraction_a_2, continued_fraction_a_3, continued_fraction_a_4, continued_fraction_a_5, continued_fraction_a_6, continued_fraction_a_7
