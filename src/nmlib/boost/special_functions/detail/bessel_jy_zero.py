"""bessel_jy_zero

Copyright (c) 2013 Christopher Kormanyos

Translated from boost/math/special_functions/detail/bessel_jy_zero.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def equation_nist_10_21_19(v, a):
    mu = v * v * 4.0
    mu_minus_one = mu - 1.0
    eight_a_inv = _div(1.0, a * 8.0)
    eight_a_inv_squared = eight_a_inv * eight_a_inv
    term3 = (mu_minus_one * 4.0 * (mu * 7.0 - 31.0))/3.0
    term5 = (mu_minus_one * 32.0 * ((mu * 83.0 - 982.0) * mu + 3779.0))/15.0
    term7 = (mu_minus_one * 64.0 * (((mu * 6949.0 - 153855.0) * mu + 1585743.0) * mu - 6277237.0))/105.0
    return a + (((-term7 * eight_a_inv_squared - term5) * eight_a_inv_squared - term3) * eight_a_inv_squared - mu_minus_one) * eight_a_inv
class equation_as_9_3_39_and_its_derivative():
    def __init__(self, zt):
        self.zeta = zt
    def __call__(self, z):
        zsq_minus_one_sqrt = _sqrt(z * z - 1.0)
        the_function = zsq_minus_one_sqrt - (_acos(_div(1.0, z)) + 0.6666666666666666 * (self.zeta * _sqrt(self.zeta)))
        its_derivative = _div(zsq_minus_one_sqrt, z)
        return [the_function, its_derivative]
def equation_as_9_5_26(v, ai_bi_root):
    v_pow_third = cbrt(v)
    v_pow_minus_two_thirds = _div(1.0, v_pow_third * v_pow_third)
    zeta = v_pow_minus_two_thirds * -ai_bi_root
    zeta_sqrt = _sqrt(zeta)
    b = -((zeta * zeta_sqrt * 2.0)/3.0 + 1.5707963267948966)
    z_estimate = (-b + _sqrt(b * b - 2.0))/2.0
    range_zmin = max(z_estimate - 1.0, 1.0)
    range_zmax = z_estimate + 1.0
    my_digits10 = 15
    iterations_allowed = 30
    iterations_used = [30]
    z = newton_raphson_iterate_13(equation_as_9_3_39_and_its_derivative(zeta), z_estimate, range_zmin, range_zmax, 24, (iterations_used, 0))
    zsq_minus_one = z * z - 1.0
    zsq_minus_one_sqrt = _sqrt(zsq_minus_one)
    b0_term_5_24 = _div(5.0, zsq_minus_one * zsq_minus_one_sqrt * 24.0)
    b0_term_1_8 = _div(1.0, zsq_minus_one_sqrt * 8.0)
    b0_term_5_48 = _div(5.0, zeta * zeta * 48.0)
    b0 = -b0_term_5_48 + _div(b0_term_5_24 + b0_term_1_8, zeta_sqrt)
    f1 = _div(z * zeta_sqrt * b0, zsq_minus_one_sqrt)
    return v * z + _div(f1, v)
def equation_nist_10_21_40_a(v):
    v_pow_third = cbrt(v)
    v_pow_minus_two_thirds = _div(1.0, v_pow_third * v_pow_third)
    return v * (((((0.043 * v_pow_minus_two_thirds - 0.0908) * v_pow_minus_two_thirds - 0.00397) * v_pow_minus_two_thirds + 1.03315) * v_pow_minus_two_thirds + 1.8557571) * v_pow_minus_two_thirds + 1.0)
class function_object_jv():
    _shared = ('my_pol',)
    def __init__(self, v):
        self.my_v = v
    def __call__(self, x):
        return cyl_bessel_j(self.my_v, x)
class function_object_jv_and_jv_prime():
    _shared = ('my_pol',)
    def __init__(self, v, order_is_zero):
        self.my_v = v
        self.my_order_is_zero = order_is_zero
    def __call__(self, x):
        j_v = 0.0
        j_v_prime = 0.0
        if self.my_order_is_zero:
            j_v = cyl_bessel_j_2(0, x)
            j_v_prime = -cyl_bessel_j_2(1, x)
        else:
            j_v = cyl_bessel_j(self.my_v, x)
            j_v_m1 = cyl_bessel_j(self.my_v - 1.0, x)
            j_v_prime = j_v_m1 - _div(self.my_v * j_v, x)
        return [j_v, j_v_prime]
def my_bisection_unreachable_tolerance(_a, _a2):
    return False
def initial_guess_3(v, m):
    guess = 0.0
    if v < 0.0:
        if m == 1 and v > -0.5:
            guess = (((((-0.2321156900729 * v - 0.1493247777488) * v - 0.15205419167239) * v + 0.07814930561249) * v - 0.17757573537688) * v + 1.542805677045663) * v + 2.404825557695773
            return guess
        vv = -v
        vv_floor = _floor(vv)
        root_hi = initial_guess_3(vv_floor, m)
        root_lo = 0.0
        if m == 1:
            root_lo = root_hi - 0.10000000149011612
            hi_end_of_bracket_is_negative = cyl_bessel_j(v, root_hi) < 0.0
            while root_lo > 2.220446049250313e-16:
                lo_end_of_bracket_is_negative = cyl_bessel_j(v, root_lo) < 0.0
                if int(hi_end_of_bracket_is_negative) != int(lo_end_of_bracket_is_negative):
                    break
                root_hi = root_lo
                if root_lo > 0.5:
                    root_lo -= 0.5
                else:
                    root_lo *= 0.75
        else:
            root_lo = initial_guess_3(vv_floor, m - 1)
        number_of_iterations = [12]
        guess_pair = bisect_5(function_object_jv(v), root_lo, root_hi, my_bisection_unreachable_tolerance, (number_of_iterations, 0))
        return (guess_pair[0] + guess_pair[1])/2.0
    if m & 0xffffffff == 1:
        if v < 2.200000047683716:
            guess = (((((-0.000834237904601 * v + 0.00759003563741) * v - 0.030640914772013) * v + 0.078232088020106) * v - 0.16966871259062) * v + 1.54218796007375) * v + 2.4048359915254633
        else:
            guess = equation_nist_10_21_40_a(v)
    else:
        if v < 2.200000047683716:
            a = (v + float((m & 0xffffffff) * 2) - 0.5) * 1.5707963267948966
            guess = equation_nist_10_21_19(v, a)
        else:
            airy_ai_root = initial_guess(m)
            guess = equation_as_9_5_26(v, airy_ai_root)
    return guess
def equation_nist_10_21_40_b(v):
    v_pow_third = cbrt(v)
    v_pow_minus_two_thirds = _div(1.0, v_pow_third * v_pow_third)
    return v * (((((-0.001 * v_pow_minus_two_thirds - 0.006) * v_pow_minus_two_thirds + 0.01198) * v_pow_minus_two_thirds + 0.260351) * v_pow_minus_two_thirds + 0.9315768) * v_pow_minus_two_thirds + 1.0)
class function_object_yv():
    _shared = ('my_pol',)
    def __init__(self, v):
        self.my_v = v
    def __call__(self, x):
        return cyl_neumann(self.my_v, x)
class function_object_yv_and_yv_prime():
    _shared = ('my_pol',)
    def __init__(self, v):
        self.my_v = v
    def __call__(self, x):
        half_epsilon = 1.1102230246251565e-16
        order_is_zero = self.my_v > -1.1102230246251565e-16 and self.my_v < 1.1102230246251565e-16
        y_v = 0.0
        y_v_prime = 0.0
        if order_is_zero:
            y_v = cyl_neumann_2(0, x)
            y_v_prime = -cyl_neumann_2(1, x)
        else:
            y_v = cyl_neumann(self.my_v, x)
            y_v_m1 = cyl_neumann(self.my_v - 1.0, x)
            y_v_prime = y_v_m1 - _div(self.my_v * y_v, x)
        return [y_v, y_v_prime]
def my_bisection_unreachable_tolerance_2(_a, _a2):
    return False
def initial_guess_4(v, m):
    guess = 0.0
    if v < 0.0:
        vv = -v
        vv_floor = _floor(vv)
        root_hi = 0.0
        root_lo = 0.0
        if m == 1:
            if vv - vv_floor < 0.5:
                root_hi = initial_guess_4(vv_floor, m)
            else:
                root_hi = initial_guess_3(vv_floor + 0.5, m)
            root_lo = root_hi - 0.10000000149011612
            hi_end_of_bracket_is_negative = cyl_neumann(v, root_hi) < 0.0
            while root_lo > 2.220446049250313e-16:
                lo_end_of_bracket_is_negative = cyl_neumann(v, root_lo) < 0.0
                if int(hi_end_of_bracket_is_negative) != int(lo_end_of_bracket_is_negative):
                    break
                root_hi = root_lo
                if root_lo > 0.5:
                    root_lo -= 0.5
                else:
                    root_lo *= 0.75
        else:
            if vv - vv_floor < 0.5:
                root_lo = initial_guess_4(vv_floor, m - 1)
                root_hi = initial_guess_4(vv_floor, m)
                root_lo += 0.009999999776482582
                root_hi += 0.009999999776482582
            else:
                root_lo = initial_guess_3(vv_floor + 0.5, m - 1)
                root_hi = initial_guess_3(vv_floor + 0.5, m)
                root_lo += 0.009999999776482582
                root_hi += 0.009999999776482582
        number_of_iterations = [12]
        guess_pair = bisect_6(function_object_yv(v), root_lo, root_hi, my_bisection_unreachable_tolerance_2, (number_of_iterations, 0))
        return (guess_pair[0] + guess_pair[1])/2.0
    if m & 0xffffffff == 1:
        if v < 2.200000047683716:
            guess = (((((-0.0025095909235652 * v + 0.021291887049053) * v - 0.076487785486526) * v + 0.159110268115362) * v - 0.241681668765196) * v + 1.4437846310885245) * v + 0.8936211519020049
        else:
            guess = equation_nist_10_21_40_b(v)
    else:
        if v < 2.200000047683716:
            a = (v + float((m & 0xffffffff) * 2) - 1.5) * 1.5707963267948966
            guess = equation_nist_10_21_19(v, a)
        else:
            airy_bi_root = initial_guess_2(m)
            guess = equation_as_9_5_26(v, airy_bi_root)
    return guess

# names of other modules; imported last because the modules refer to each other
from ...special_functions.bessel import cyl_bessel_j, cyl_bessel_j_2, cyl_neumann, cyl_neumann_2
from ...special_functions.cbrt import cbrt
from ...special_functions.detail.airy_ai_bi_zero import initial_guess, initial_guess_2
from ...tools.roots import bisect_5, bisect_6, newton_raphson_iterate_13
