"""gamma

Copyright John Maddock 2006-7, 2013-20.
Copyright Paul A. Bristow 2007, 2013-14.
Copyright Nikhar Agrawal 2013-14
Copyright Christopher Kormanyos 2013-14, 2020, 2024
Copyright Matt Borland 2024.

Translated from boost/math/special_functions/gamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _fpclassify, _isinf, _sign

def is_odd(v):
    i = _i32(v)
    return (i & 1) != 0
def is_odd_2(v):
    return is_odd(v)
def sinpx(z):
    sign = 1
    if z < 0.0:
        z = -z
    fl = _floor(z)
    dist = 0.0
    if is_odd_2(fl):
        fl += 1.0
        dist = fl - z
        sign = -sign
    else:
        dist = z - fl
    if dist > 0.5:
        dist = 1.0 - dist
    result = _sin(dist * 3.141592653589793)
    return float(sign) * z * result
def gamma_imp_final(z):
    result = 1.0
    function = 'boost::math::tgamma<%1%>(%1%)'
    if z <= 0.0:
        while z < 0.0:
            result = _div(result, z)
            z += 1.0
    if _floor(z) == z and z < 170.0:
        result *= unchecked_factorial((itrunc(z) - 1) & 0xffffffff)
    elif z < 1.4901161193847656e-08:
        if z < 5.562684646268003e-309:
            result = _raise_overflow_error(function, None)
        result *= _div(1.0, z) - 0.5772156649015329
    else:
        result *= lanczos13m53_lanczos_sum(z)
        zgh = z + lanczos13m53_g() - 0.5
        lzgh = _log(zgh)
        if z * lzgh > log_max_value():
            if (lzgh * z)/2.0 > log_max_value():
                return float(_sign(result)) * _raise_overflow_error(function, 'Result of tgamma is too large to represent.')
            hp = _pow(zgh, z/2.0 - 0.25)
            result *= _div(hp, _exp(zgh))
            if _div(1.7976931348623157e+308, hp) < result:
                return float(_sign(result)) * _raise_overflow_error(function, 'Result of tgamma is too large to represent.')
            result *= hp
        else:
            result *= _div(_pow(zgh, z - 0.5), _exp(zgh))
    return result
def gamma_imp(z):
    result = 1.0
    function = 'boost::math::tgamma<%1%>(%1%)'
    if z <= 0.0:
        if _floor(z) == z:
            return _raise_pole_error(function, 'Evaluation of tgamma at a negative integer %1%.', z)
        if z <= -20.0:
            try:
                result = gamma_imp_final(-z) * sinpx(z)
            except _overflow_error:
                return 0.0
            result = _div(-3.141592653589793, result)
            if result == 0.0:
                return 0.0
            return result
    return gamma_imp_final(z)
def lgamma_imp_final(z, sign):
    function = 'boost::math::lgamma<%1%>(%1%)'
    result = 0.0
    sresult = 1
    if z < 1.4901161193847656e-08:
        if 0.0 == z:
            return _raise_pole_error(function, 'Evaluation of lgamma at %1%.', z)
        if 4.0 * abs(z) < 2.220446049250313e-16:
            result = -_log(abs(z))
        else:
            result = _log(abs(_div(1.0, z) - 0.5772156649015329))
        if z < 0.0:
            sresult = -1
    elif z < 15.0:
        result = lgamma_small_imp(z, z - 1.0, z - 2.0)
    elif (z >= 3.0 and z < 100.0) and True:
        result = _log(gamma_imp(z))
    else:
        zgh = z + lanczos13m53_g() - 0.5
        result = _log(zgh) - 1.0
        result *= z - 0.5
        if result * 2.220446049250313e-16 < 20.0:
            result += _log(lanczos13m53_lanczos_sum_expG_scaled(z))
    if sign is not None:
        sign[0][sign[1]] = sresult
    return result
def lgamma_imp(z, sign):
    if z <= -1.4901161193847656e-08:
        function = 'boost::math::lgamma<%1%>(%1%)'
        result = 0.0
        sresult = 1
        if _floor(z) == z:
            return _raise_pole_error(function, 'Evaluation of lgamma at a negative integer %1%.', z)
        t = sinpx(z)
        z = -z
        if t < 0.0:
            t = -t
        else:
            sresult = -sresult
        result = _log(3.141592653589793) - lgamma_imp_final(z, None) - _log(t)
        if sign is not None:
            sign[0][sign[1]] = sresult
        return result
    return lgamma_imp_final(z, sign)
class upper_incomplete_gamma_fract():
    def __init__(self, a1, z1):
        self.z = z1 - a1 + 1.0
        self.a = a1
        self.k = 0
    def __call__(self):
        self.k += 1
        self.z += 2.0
        return [float(self.k) * (self.a - float(self.k)), self.z]
def upper_gamma_fraction(a, z, eps):
    f = upper_incomplete_gamma_fract(a, z)
    return _div(1.0, z - a + 1.0 + continued_fraction_a_8(f, eps))
class lower_incomplete_gamma_series():
    def __init__(self, a1, z1):
        self.a = a1
        self.z = z1
        self.result = 1.0
    def __call__(self):
        r = self.result
        self.a += 1.0
        self.result *= _div(self.z, self.a)
        return r
def lower_gamma_series(a, z, init_value):
    s = lower_incomplete_gamma_series(a, z)
    max_iter = [1000000]
    factor = 2.220446049250313e-16
    result = sum_series_3(s, factor, (max_iter, 0), init_value)
    check_series_iterations('boost::math::detail::lower_gamma_series<%1%>(%1%)', max_iter[0])
    return result
def minimum_argument_for_bernoulli_recursion():
    digits10_of_type = 15.0
    min_arg = 25
    d2_minus_one = 48.83388900756836
    limit = _ceil(_f32(_exp((48.83388900756836 * _f32(_log(2.0)))/20.0)))
    min_arg = _i32(min(25.5, limit))
    return min_arg
def bernoulli_stirling_series(z):
    number_of_bernoullis_b2n = 1000000
    one_over_x_pow_two_n_minus_one = _div(1.0, z)
    one_over_x2 = one_over_x_pow_two_n_minus_one * one_over_x_pow_two_n_minus_one
    sum_ = bernoulli_b2n_2(1)/2.0 * one_over_x_pow_two_n_minus_one
    target_epsilon_to_break_loop = sum_ * 2.220446049250313e-16
    last_term = 2.0 * sum_
    n = 2
    while True:
        one_over_x_pow_two_n_minus_one *= one_over_x2
        n2 = n * 2
        term = _div(bernoulli_b2n_2(_s32(n)) * one_over_x_pow_two_n_minus_one, float(n2 * ((n2 - 1) & 0xffffffffffffffff)))
        if n >= 3 and abs(term) < target_epsilon_to_break_loop:
            break
        if n > 1000000:
            return _raise_evaluation_error('bernoulli_stirling_series<%1%>()', 'Exceeded maximum series iterations without reaching convergence, best approximation was %1%', sum_)
        sum_ += term
        fterm = abs(term)
        if fterm > last_term:
            return _raise_evaluation_error('bernoulli_stirling_series<%1%>()', 'Series became divergent without reaching convergence, best approximation was %1%', sum_)
        last_term = fterm
        n += 1
    return sum_
def tgammap1m1_imp(dz):
    result = 0.0
    if dz < 0.0:
        if dz < -0.5:
            result = tgamma_5(1.0 + dz) - 1.0
        else:
            result = expm1(-log1p(dz) + lgamma_small_imp(dz + 2.0, dz + 1.0, dz))
    else:
        if dz < 2.0:
            result = expm1(lgamma_small_imp(dz + 1.0, dz, dz - 1.0))
        else:
            result = tgamma_5(1.0 + dz) - 1.0
    return result
class small_gamma2_series():
    def __init__(self, a_, x_):
        self.result = -x_
        self.x = -x_
        self.apn = a_ + 1.0
        self.n = 1
    def __call__(self):
        r = _div(self.result, self.apn)
        self.result *= self.x
        self.result = _div(self.result, float(_preinc((self.__dict__, 'n'), 1)))
        self.apn += 1.0
        return r
def full_igamma_prefix(a, z):
    if z > 1.7976931348623157e+308 or (a > 0.0 and z == 0.0):
        return 0.0
    alz = a * _log(z)
    prefix = 0.0
    if z >= 1.0:
        if alz < log_max_value() and -z > log_min_value():
            prefix = _pow(z, a) * _exp(-z)
        elif a >= 1.0:
            prefix = _pow(_div(z, _exp(_div(z, a))), a)
        else:
            prefix = _exp(alz - z)
    else:
        if alz > log_min_value():
            prefix = _pow(z, a) * _exp(-z)
        elif _div(z, a) < log_max_value():
            prefix = _pow(_div(z, _exp(_div(z, a))), a)
        else:
            prefix = _exp(alz - z)
    if _fpclassify(prefix) == 1:
        return _raise_overflow_error('boost::math::detail::full_igamma_prefix<%1%>(%1%, %1%)', 'Result of incomplete gamma function is too large to represent.')
    return prefix
def regularised_gamma_prefix(a, z):
    if z >= 1.7976931348623157e+308 or (a > 0.0 and z == 0.0):
        return 0.0
    agh = a + lanczos13m53_g() - 0.5
    prefix = 0.0
    d = _div(z - a - lanczos13m53_g() + 0.5, agh)
    if a < 1.0:
        if z <= log_min_value() or a < 5.562684646268003e-309:
            return _exp(a * _log(z) - z - lgamma_imp(a, None))
        return _div(_pow(z, a) * _exp(-z), gamma_imp(a))
    elif abs(d * d * a) <= 100.0 and a > 150.0:
        prefix = a * log1pmx(d) + _div(z * (0.5 - lanczos13m53_g()), agh)
        prefix = _exp(prefix)
    else:
        alz = a * _log(_div(z, agh))
        amz = a - z
        if min(alz, amz) <= log_min_value() or max(alz, amz) >= log_max_value():
            amza = _div(amz, a)
            if min(alz, amz)/2.0 > log_min_value() and max(alz, amz)/2.0 < log_max_value():
                sq = _pow(_div(z, agh), a/2.0) * _exp(amz/2.0)
                prefix = sq * sq
            elif (min(alz, amz)/4.0 > log_min_value() and max(alz, amz)/4.0 < log_max_value()) and z > a:
                sq2 = _pow(_div(z, agh), a/4.0) * _exp(amz/4.0)
                prefix = sq2 * sq2
                prefix *= prefix
            elif amza > log_min_value() and amza < log_max_value():
                prefix = _pow(_div(z * _exp(amza), agh), a)
            else:
                prefix = _exp(alz + amz)
        else:
            prefix = _pow(_div(z, agh), a) * _exp(amz)
    prefix *= _div(_sqrt(agh/2.718281828459045), lanczos13m53_lanczos_sum_expG_scaled(a))
    return prefix
def tgamma_small_upper_part(a, x, pgam, invert, pderivative):
    result = tgamma1pm1(a)
    if pgam is not None:
        pgam[0][pgam[1]] = _div(result + 1.0, a)
    p = powm1_2(x, a)
    result -= p
    result = _div(result, a)
    s = small_gamma2_series(a, x)
    max_iter = [999990]
    p += 1.0
    if pderivative is not None:
        pderivative[0][pderivative[1]] = _div(p, pgam[0][pgam[1]] * _exp(x))
    init_value = pgam[0][pgam[1]] if invert else 0.0
    result = -p * sum_series_5(s, 2.220446049250313e-16, (max_iter, 0), _div(init_value - result, p))
    check_series_iterations('boost::math::tgamma_small_upper_part<%1%>(%1%, %1%)', max_iter[0])
    if invert:
        result = -result
    return result
def finite_gamma_q(a, x, pderivative):
    e = _exp(-x)
    sum_ = e
    if sum_ != 0.0:
        term = sum_
        n = 1
        while float(n) < a:
            term = _div(term, float(n))
            term *= x
            sum_ += term
            n += 1
    if pderivative is not None:
        pderivative[0][pderivative[1]] = _div(e * _pow(x, a), unchecked_factorial(itrunc(a - 1.0) & 0xffffffff))
    return sum_
def finite_half_gamma_q(a, x, p_derivative):
    e = erfc(_sqrt(x))
    if e != 0.0 and a > 1.0:
        term = _div(_exp(-x), _sqrt(3.141592653589793 * x))
        term *= x
        term = term/0.5
        sum_ = term
        n = 2
        while float(n) < a:
            term = _div(term, float(n) - 0.5)
            term *= x
            sum_ += term
            n += 1
        e += sum_
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = 0.0
    elif p_derivative is not None:
        p_derivative[0][p_derivative[1]] = (_sqrt(x) * _exp(-x))/1.772453850905516
    return e
class incomplete_tgamma_large_x_series():
    def __init__(self, a, x):
        self.a_poch = a - 1.0
        self.z = x
        self.term = 1.0
    def __call__(self):
        result = self.term
        self.term *= _div(self.a_poch, self.z)
        self.a_poch -= 1.0
        return result
def incomplete_tgamma_large_x(a, x):
    s = incomplete_tgamma_large_x_series(a, x)
    max_iter = [1000000]
    result = sum_series_26(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::tgamma<%1%>(%1%,%1%)', max_iter[0])
    return result
def gamma_incomplete_imp_final(a, x, normalised, invert, p_derivative):
    result = 0.0
    is_int = False
    is_half_int = False
    is_small_a = (a < 30.0 and a <= x + 1.0) and x < log_max_value()
    if is_small_a:
        fa = _floor(a)
        is_int = fa == a
        is_half_int = False if is_int else abs(fa - a) == 0.5
    else:
        is_int = is_half_int = False
    eval_method = 0
    if x == 0.0:
        eval_method = 2
    elif is_int and x > 0.6:
        invert = not invert
        eval_method = 0
    elif is_half_int and x > 0.2:
        invert = not invert
        eval_method = 1
    elif x < 1.4901161193847656e-08 and a > 1.0:
        eval_method = 6
    elif x > 1000.0 and (a < x or _div(abs(a - 50.0), x) < 1.0):
        invert = not invert
        eval_method = 7
    elif x < 0.5:
        if _div(-0.4, _log(x)) < a:
            eval_method = 2
        else:
            eval_method = 3
    elif x < 1.1:
        if x * 0.75 < a:
            eval_method = 2
        else:
            eval_method = 3
    else:
        use_temme = False
        if (normalised and True) and a > 20.0:
            sigma = abs(_div(x - a, a))
            if a > 200.0 and True:
                if _div(20.0, a) > sigma * sigma:
                    use_temme = True
            elif sigma < (0.30000001192092896 if x < a and a < 50.0 else 0.4000000059604645):
                use_temme = True
        if use_temme:
            eval_method = 5
        else:
            if x - _div(1.0, 3.0 * x) < a:
                eval_method = 2
            else:
                eval_method = 4
                invert = not invert
    if eval_method == 0:
        result = finite_gamma_q(a, x, p_derivative)
        if not normalised:
            result *= tgamma_5(a)
    elif eval_method == 1:
        result = finite_half_gamma_q(a, x, p_derivative)
        if not normalised:
            result *= tgamma_5(a)
        if p_derivative is not None and p_derivative[0][p_derivative[1]] == 0.0:
            p_derivative[0][p_derivative[1]] = regularised_gamma_prefix(a, x)
    elif eval_method == 2:
        result = regularised_gamma_prefix(a, x) if normalised else full_igamma_prefix(a, x)
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = result
        if result != 0.0:
            init_value = 0.0
            optimised_invert = False
            if invert:
                init_value = 1.0 if normalised else tgamma_5(a)
                if (normalised or result >= 1.0) or 1.7976931348623157e+308 * result > init_value:
                    init_value = _div(init_value, result)
                    if (normalised or a < 1.0) or _div(1.7976931348623157e+308, a) > init_value:
                        init_value *= -a
                        optimised_invert = True
                    else:
                        init_value = 0.0
                else:
                    init_value = 0.0
            result *= _div(lower_gamma_series(a, x, init_value), a)
            if optimised_invert:
                invert = False
                result = -result
    elif eval_method == 3:
        invert = not invert
        g = [0.0]
        result = tgamma_small_upper_part(a, x, (g, 0), invert, p_derivative)
        invert = False
        if normalised:
            result = _div(result, g[0])
    elif eval_method == 4:
        result = regularised_gamma_prefix(a, x) if normalised else full_igamma_prefix(a, x)
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = result
        if result != 0.0:
            result *= upper_gamma_fraction(a, x, 2.220446049250313e-16)
    elif eval_method == 5:
        result = igamma_temme_large(a, x)
        if x >= a:
            invert = not invert
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = regularised_gamma_prefix(a, x)
    elif eval_method == 6:
        if not normalised:
            result = _div(_pow(x, a), a)
        else:
            try:
                result = _div(_pow(x, a), tgamma_5(a + 1.0))
            except _overflow_error:
                result = 0.0
        result *= 1.0 - _div(a * x, a + 1.0)
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = regularised_gamma_prefix(a, x)
    elif eval_method == 7:
        result = regularised_gamma_prefix(a, x) if normalised else full_igamma_prefix(a, x)
        if p_derivative is not None:
            p_derivative[0][p_derivative[1]] = result
        result = _div(result, x)
        if result != 0.0:
            result *= incomplete_tgamma_large_x(a, x)
    if normalised and result > 1.0:
        result = 1.0
    if invert:
        gam = 1.0 if normalised else tgamma_5(a)
        result = gam - result
    if p_derivative is not None:
        if x == 0.0 or (x < 1.0 and 1.7976931348623157e+308 * x < p_derivative[0][p_derivative[1]]):
            p_derivative[0][p_derivative[1]] = 8.988465674311579e+307
        else:
            p_derivative[0][p_derivative[1]] = _div(p_derivative[0][p_derivative[1]], x)
    return result
def gamma_incomplete_imp(a, x, normalised, invert, p_derivative):
    function = 'boost::math::gamma_p<%1%>(%1%, %1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'Argument a to the incomplete gamma function must be greater than zero (got a=%1%).', a)
    if x < 0.0:
        return _raise_domain_error(function, 'Argument x to the incomplete gamma function must be >= 0 (got x=%1%).', x)
    result = 0.0
    if (x > 0.0 and a >= 170.0) and not normalised:
        if invert and a * 4.0 < x:
            result = a * _log(x) - x
            result += _log(upper_gamma_fraction(a, x, 2.220446049250313e-16))
        elif not invert and a > 4.0 * x:
            result = a * _log(x) - x
            init_value = 0.0
            result += _log(_div(lower_gamma_series(a, x, init_value), a))
        else:
            result = gamma_incomplete_imp_final(a, x, True, invert, p_derivative)
            if result == 0.0:
                if invert:
                    result = 1.0 + _div(1.0, 12.0 * a) + _div(1.0, 288.0 * a * a)
                    result = _log(result) - a + (a - 0.5) * _log(a) + _log(2.5066282746310007)
                else:
                    result = a * _log(x) - x
                    init_value2 = 0.0
                    result += _log(_div(lower_gamma_series(a, x, init_value2), a))
            else:
                result = _log(result) + lgamma_4(a)
        if result > log_max_value():
            return _raise_overflow_error(function, None)
        return _exp(result)
    return gamma_incomplete_imp_final(a, x, normalised, invert, p_derivative)
def lgamma_incomplete_imp(a, x):
    function = 'boost::math::lgamma_q<%1%>(%1%, %1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'Argument a to the incomplete gamma function must be greater than zero (got a=%1%).', a)
    if x < 0.0:
        return _raise_domain_error(function, 'Argument x to the incomplete gamma function must be >= 0 (got x=%1%).', x)
    if _isinf(x):
        return -_raise_overflow_error(function, None)
    if (x > 1000.0 or x > log_max_value() - 10.0) and a + 50.0 < x:
        return _log(incomplete_tgamma_large_x(a, x)) + a * _log(x) - x - lgamma_4(a) - _log(x)
    need_p = False
    if x < 0.5 and _div(-0.4, _log(x)) < a:
        need_p = True
    elif (x < 1.1 and x >= 0.5) and x * 0.75 < a:
        need_p = True
    elif x < a and x >= 1.1:
        need_p = True
    if need_p:
        return log1p(-gamma_p(a, x))
    return _log(gamma_q(a, x))
def log_regularised_gamma_prefix(a, x):
    if a < 1.0:
        return a * _log(x) - x - lgamma_4(a)
    agh = a + lanczos13m53_g() - 0.5
    d = _div(x - a - lanczos13m53_g() + 0.5, agh)
    return a * log1pmx(d) + _div(x * (0.5 - lanczos13m53_g()), agh) + (_log(agh) - 1.0)/2.0 - _log(lanczos13m53_lanczos_sum_expG_scaled(a))
def lgamma_incomplete_lower_imp(a, x):
    function = 'boost::math::lgamma_p<%1%>(%1%, %1%)'
    if a <= 0.0:
        return _raise_domain_error(function, 'Argument a to the incomplete gamma function must be greater than zero (got a=%1%).', a)
    if x < 0.0:
        return _raise_domain_error(function, 'Argument x to the incomplete gamma function must be >= 0 (got x=%1%).', x)
    if x == 0.0:
        return -_raise_overflow_error(function, None)
    if (a > 4.0 * x and a >= 170.0) or (_div(-0.4, _log(x)) < a and x < 1.0):
        return _log(lower_gamma_series(a, x, 0.0)) - _log(a) + a * _log(x) - x - lgamma_4(a)
    need_p = False
    if (x < 1.1 and x >= 0.5) and x * 0.75 < a:
        need_p = True
    elif x < a and x >= 1.1:
        need_p = True
    if need_p:
        accurate_log_prefix = True
        if (True and x < a) and a > 1000.0:
            return log_regularised_gamma_prefix(a, x) + _log(_div(lower_gamma_series(a, x, 0.0), a))
        p = gamma_p(a, x)
        if p >= 2.2250738585072014e-308:
            return _log(p)
        return log_regularised_gamma_prefix(a, x) + _log(_div(lower_gamma_series(a, x, 0.0), a))
    return log1p(-gamma_q(a, x))
def tgamma_delta_ratio_imp_lanczos_final(z, delta):
    zgh = z + lanczos13m53_g() - 0.5
    result = 0.0
    if z + delta == z:
        result = _exp(-delta)
    else:
        if abs(delta) < 10.0:
            result = _exp((0.5 - z) * log1p(_div(delta, zgh)))
        else:
            result = _pow(_div(zgh, zgh + delta), z - 0.5)
        result *= _div(lanczos13m53_lanczos_sum(z), lanczos13m53_lanczos_sum(z + delta))
    result *= _pow(_div(2.718281828459045, zgh + delta), delta)
    return result
def tgamma_delta_ratio_imp_lanczos(z, delta):
    if z < 2.220446049250313e-16:
        if 170.0 < delta:
            ratio = tgamma_delta_ratio_imp_lanczos_final(delta, 170.0 - delta)
            ratio *= z
            ratio *= 4.269068009004705e+304
            return _div(1.0, ratio)
        return _div(1.0, z * tgamma_5(z + delta))
    return tgamma_delta_ratio_imp_lanczos_final(z, delta)
def tgamma_delta_ratio_imp(z, delta):
    if z <= 0.0 or z + delta <= 0.0:
        return _div(tgamma_5(z), tgamma_5(z + delta))
    if _floor(delta) == delta:
        if _floor(z) == z:
            if z <= 170.0 and z + delta <= 170.0:
                return _div(unchecked_factorial(((itrunc(z) & 0xffffffff) - 1) & 0xffffffff), unchecked_factorial(((itrunc(z + delta) & 0xffffffff) - 1) & 0xffffffff))
        if abs(delta) < 20.0:
            if delta == 0.0:
                return 1.0
            if delta < 0.0:
                z -= 1.0
                result = z
                while 0.0 != (delta := delta + 1.0):
                    z -= 1.0
                    result *= z
                return result
            result2 = _div(1.0, z)
            while 0.0 != (delta := delta - 1.0):
                z += 1.0
                result2 = _div(result2, z)
            return result2
    return tgamma_delta_ratio_imp_lanczos(z, delta)
def tgamma_ratio_imp(x, y):
    if x <= 0.0 or _isinf(x):
        return _raise_domain_error('boost::math::tgamma_ratio<%1%>(%1%, %1%)', 'Gamma function ratios only implemented for positive arguments (got a=%1%).', x)
    if y <= 0.0 or _isinf(y):
        return _raise_domain_error('boost::math::tgamma_ratio<%1%>(%1%, %1%)', 'Gamma function ratios only implemented for positive arguments (got b=%1%).', y)
    if x <= 2.2250738585072014e-308:
        shift = _ldexp(1.0, 53)
        return shift * tgamma_ratio_imp(x * shift, y)
    if x < 170.0 and y < 170.0:
        return _div(tgamma_5(x), tgamma_5(y))
    prefix = 1.0
    if x < 1.0:
        if y < 340.0:
            prefix = _div(prefix, x)
            x += 1.0
            while y >= 170.0:
                y -= 1.0
                prefix = _div(prefix, y)
            return _div(prefix * tgamma_5(x), tgamma_5(y))
        return _exp(lgamma_4(x) - lgamma_4(y))
    if y < 1.0:
        if x < 340.0:
            prefix *= y
            y += 1.0
            while x >= 170.0:
                x -= 1.0
                prefix *= x
            return _div(prefix * tgamma_5(x), tgamma_5(y))
        return _raise_overflow_error('tgamma_ratio', None)
    return tgamma_delta_ratio(x, y - x)
def gamma_p_derivative_imp(a, x):
    if a <= 0.0:
        return _raise_domain_error('boost::math::gamma_p_derivative<%1%>(%1%, %1%)', 'Argument a to the incomplete gamma function must be greater than zero (got a=%1%).', a)
    if x < 0.0:
        return _raise_domain_error('boost::math::gamma_p_derivative<%1%>(%1%, %1%)', 'Argument x to the incomplete gamma function must be >= 0 (got x=%1%).', x)
    if x == 0.0:
        return 0.0 if a > 1.0 else (1.0 if a == 1.0 else _raise_overflow_error('boost::math::gamma_p_derivative<%1%>(%1%, %1%)', None))
    f1 = regularised_gamma_prefix(a, x)
    if f1 == 0.0:
        f1 = a * _log(x) - x - lgamma_4(a) - _log(x)
        f1 = _exp(f1)
    else:
        f1 = _div(f1, x)
    return f1
def tgamma(z):
    return checked_narrowing_cast(gamma_imp(z), 'boost::math::tgamma<%1%>(%1%)')
def tgamma_2(a, z):
    return checked_narrowing_cast(gamma_incomplete_imp(a, z, False, True, None), 'boost::math::tgamma<%1%>(%1%, %1%)')
def tgamma_3(a, z):
    return tgamma_2(a, z)
def lgamma(z, sign):
    return checked_narrowing_cast(lgamma_imp(z, sign), 'boost::math::lgamma<%1%>(%1%)')
def lgamma_2(z, sign):
    return checked_narrowing_cast(lgamma_imp(float(z), sign), 'boost::math::lgamma<%1%>(%1%)')
def lgamma_3(z, sign):
    return lgamma(z, sign)
def lgamma_4(x):
    return lgamma(x, None)
def lgamma_5(x):
    return lgamma_2(x, None)
def lgamma_6(x):
    return lgamma(x, None)
def tgamma1pm1(z):
    return checked_narrowing_cast(tgammap1m1_imp(z), 'boost::math::tgamma1pm1<%!%>(%1%)')
def tgamma1pm1_2(z):
    return tgamma1pm1(z)
def tgamma_4(a, z):
    return tgamma_3(a, z)
def tgamma_5(a):
    return tgamma(a)
def tgamma_6(z):
    return tgamma_5(z)
def tgamma_lower(a, z):
    return checked_narrowing_cast(gamma_incomplete_imp(a, z, False, False, None), 'tgamma_lower<%1%>(%1%, %1%)')
def tgamma_lower_2(a, z):
    return tgamma_lower(a, z)
def gamma_q(a, z):
    return checked_narrowing_cast(gamma_incomplete_imp(a, z, True, True, None), 'gamma_q<%1%>(%1%, %1%)')
def gamma_q_2(a, z):
    return gamma_q(a, z)
def lgamma_q(a, z):
    return checked_narrowing_cast(lgamma_incomplete_imp(a, z), 'lgamma_q<%1%>(%1%, %1%)')
def lgamma_q_2(a, z):
    return lgamma_q(a, z)
def lgamma_p(a, z):
    return checked_narrowing_cast(lgamma_incomplete_lower_imp(a, z), 'lgamma_p<%1%>(%1%, %1%)')
def lgamma_p_2(a, z):
    return lgamma_p(a, z)
def gamma_p(a, z):
    return checked_narrowing_cast(gamma_incomplete_imp(a, z, True, False, None), 'gamma_p<%1%>(%1%, %1%)')
def gamma_p_2(a, z):
    return gamma_p(a, z)
def tgamma_delta_ratio(z, delta):
    return checked_narrowing_cast(tgamma_delta_ratio_imp(z, delta), 'boost::math::tgamma_delta_ratio<%1%>(%1%, %1%)')
def tgamma_delta_ratio_2(z, delta):
    return tgamma_delta_ratio(z, delta)
def tgamma_ratio(a, b):
    return checked_narrowing_cast(tgamma_ratio_imp(a, b), 'boost::math::tgamma_delta_ratio<%1%>(%1%, %1%)')
def tgamma_ratio_2(a, b):
    return tgamma_ratio(a, b)
def gamma_p_derivative(a, x):
    return checked_narrowing_cast(gamma_p_derivative_imp(a, x), 'boost::math::gamma_p_derivative<%1%>(%1%, %1%)')
def gamma_p_derivative_2(a, x):
    return gamma_p_derivative(a, x)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import check_series_iterations, checked_narrowing_cast
from ..special_functions.bernoulli import bernoulli_b2n_2
from ..special_functions.detail.igamma_large import igamma_temme_large
from ..special_functions.detail.lgamma_small import lgamma_small_imp
from ..special_functions.detail.unchecked_factorial import unchecked_factorial
from ..special_functions.erf import erfc
from ..special_functions.expm1 import expm1
from ..special_functions.lanczos import lanczos13m53_g, lanczos13m53_lanczos_sum, lanczos13m53_lanczos_sum_expG_scaled
from ..special_functions.log1p import log1p, log1pmx
from ..special_functions.powm1 import powm1_2
from ..special_functions.trunc import itrunc
from ..tools.fraction import continued_fraction_a_8
from ..tools.precision import log_max_value, log_min_value
from ..tools.series import sum_series_26, sum_series_3, sum_series_5
