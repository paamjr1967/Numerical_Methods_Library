"""polygamma

Copyright 2013 Nikhar Agrawal
Copyright 2013 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2013 Paul Bristow

Translated from boost/math/special_functions/detail/polygamma.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _sign

_function_54 = None
def function_54():
    global _function_54
    if _function_54 is None:
        _function_54 = 'boost::math::polygamma<%1%>(int, %1%)'
    return _function_54
digits = [53]
_table = None
def table():
    global _table
    if _table is None:
        _table = [[-1.0]*1 for _ in range(1)]
    return _table
def polygamma_atinfinityplus(n, x, function):
    use_factorial = n <= 170 or lgamma_4(float(n)) < log_max_value()
    x_exponent = [0]
    x_mantissa = _frexp(x, (x_exponent, 0))
    factorial_exponent = [0]
    factorial_mantissa = 0.0
    exponent = 0
    mantissa = 0.0
    clamped = (lambda e: _s32(max(min(e, 1073741823), -1073741824)))
    if use_factorial:
        factorial_mantissa = _frexp(factorial((n - 1) & 0xffffffff), (factorial_exponent, 0))
        mantissa = factorial_mantissa * _pow(x_mantissa, float(-n - 1))
        exponent = factorial_exponent[0] - (n + 1) * x_exponent[0]
    if float(n) + x == x:
        if n == 1:
            return _div(1.0, x)
        if use_factorial:
            return float(1 if (n & 1) != 0 else -1) * _ldexp(factorial_mantissa * _pow(x_mantissa, float(-n)), clamped(factorial_exponent[0] - n * x_exponent[0]))
        return float(1 if (n & 1) != 0 else -1) * _exp(lgamma_4(float(n)) - float(n) * _log(x))
    term = 0.0
    sum_ = 0.0
    part_term = 0.0
    x_squared = x * x
    if not use_factorial:
        part_term = lgamma_5(n) - float(n + 1) * _log(x)
        sum_ = _exp(part_term + _log(float(n) + 2.0 * x) - 0.6931471805599453)
        part_term += _log(float(n) * float(n + 1)) - 0.6931471805599453 - _log(x)
        part_term = _exp(part_term)
    else:
        sum_ = _ldexp((mantissa * _ldexp(float(n) + 2.0 * x, -x_exponent[0]))/2.0, clamped(exponent + x_exponent[0]))
        part_term = _ldexp(_div(mantissa * ((float(n) * float(n + 1))/2.0), x_mantissa), clamped(exponent - x_exponent[0]))
    if sum_ == 0.0:
        return sum_
    k = 1
    while True:
        term = part_term * bernoulli_b2n(_s32(k))
        sum_ += term
        if abs(_div(term, sum_)) < 2.220446049250313e-16:
            break
        k += 1
        part_term *= float(((((n & 0xffffffff) + 2 * k) & 0xffffffff) - 2) & 0xffffffff) * float((((n - 1) & 0xffffffff) + 2 * k) & 0xffffffff)
        part_term = _div(part_term, float(((2 * k - 1) & 0xffffffff) * 2 * k))
        part_term = _div(part_term, x_squared)
        if k > 1000000:
            return _raise_evaluation_error(function, 'Series did not converge, closest value was %1%', sum_)
    if (n - 1 & 1) != 0:
        sum_ = -sum_
    return sum_
def polygamma_attransitionplus(n, x, function):
    d4d = 6
    N = 6 + 4 * n
    m = n
    iter_ = N - itrunc_3(x)
    if iter_ > 1000000:
        return _raise_evaluation_error(function, (str(str('Exceeded maximum series evaluations evaluating at n = ') + str(_to_string(n))) + str(' and x = %1%')), x)
    minus_m_minus_one = -m - 1
    z = x
    sum0 = 0.0
    z_plus_k_pow_minus_m_minus_one = 0.0
    if _log(z + float(iter_)) * float(minus_m_minus_one) > -log_max_value():
        for k in range(1, iter_ + 1):
            z_plus_k_pow_minus_m_minus_one = _pow(z, float(minus_m_minus_one))
            sum0 += z_plus_k_pow_minus_m_minus_one
            z += 1.0
        sum0 *= factorial(n & 0xffffffff)
    else:
        for k2 in range(1, iter_ + 1):
            log_term = _log(z) * float(minus_m_minus_one) + lgamma_4(float(n + 1))
            sum0 += _exp(log_term)
            z += 1.0
    if (n - 1 & 1) != 0:
        sum0 = -sum0
    return sum0 + polygamma_atinfinityplus(n, z, function)
def polygamma_nearzero(n, x, function):
    scale = factorial(n & 0xffffffff)
    factorial_part = 1.0
    prefix = _pow(x, float(n + 1))
    if prefix == 0.0:
        return _raise_overflow_error(function, None)
    prefix = _div(1.0, prefix)
    if prefix > 9007199254740992.0:
        return float(1 if (n & 1) != 0 else -1) * (_raise_overflow_error(function, None) if _div(1.7976931348623157e+308, prefix) < scale else prefix * scale)
    sum_ = prefix
    k = 0
    while True:
        term = factorial_part * zeta(float((((k + (n & 0xffffffff)) & 0xffffffff) + 1) & 0xffffffff))
        sum_ += term
        if abs(term) < abs(sum_ * 2.220446049250313e-16):
            break
        k += 1
        factorial_part *= _div(-x * float(((n & 0xffffffff) + k) & 0xffffffff), float(k))
        if k > 1000000:
            return _raise_evaluation_error(function, 'Series did not converge, best value is %1%', sum_)
    if _div(1.7976931348623157e+308, scale) < sum_:
        return _raise_overflow_error(function, None)
    sum_ *= scale
    return sum_ if (n & 1) != 0 else -sum_
def poly_cot_pi(n, x, xc, function):
    s = sin_pi(x) if abs(x) < abs(xc) else sin_pi(xc)
    c = cos_pi(x) if abs(x) < abs(xc) else -cos_pi(xc)
    if n == 1:
        return _div(-3.141592653589793, s * s)
    elif n == 2:
        return _div(19.739208802178716 * c, pow__3(s))
    elif n == 3:
        P = [-2, -4]
        return _div(pow__3(3.141592653589793) * evaluate_even_polynomial_3(P, c), pow__4(s))
    elif n == 4:
        P2 = [16, 8]
        return _div(pow__4(3.141592653589793) * c * evaluate_even_polynomial_3(P2, c), pow__5(s))
    elif n == 5:
        P3 = [-16, -88, -16]
        return _div(pow__5(3.141592653589793) * evaluate_even_polynomial_4(P3, c), pow__6(s))
    elif n == 6:
        P4 = [272, 416, 32]
        return _div(pow__6(3.141592653589793) * c * evaluate_even_polynomial_4(P4, c), pow__7(s))
    elif n == 7:
        P5 = [-272, -2880, -1824, -64]
        return _div(pow__7(3.141592653589793) * evaluate_even_polynomial_5(P5, c), pow__8(s))
    elif n == 8:
        P6 = [7936, 24576, 7680, 128]
        return _div(pow__8(3.141592653589793) * c * evaluate_even_polynomial_5(P6, c), pow__9(s))
    elif n == 9:
        P7 = [-7936, -137216, -185856, -31616, -256]
        return _div(pow__9(3.141592653589793) * evaluate_even_polynomial_6(P7, c), pow__10(s))
    elif n == 10:
        P8 = [353792, 1841152, 1304832, 128512, 512]
        return _div(pow__10(3.141592653589793) * c * evaluate_even_polynomial_6(P8, c), pow__11(s))
    elif n == 11:
        P9 = [-353792, -9061376, -21253376, -8728576, -518656, -1024]
        return _div(pow__11(3.141592653589793) * evaluate_even_polynomial_7(P9, c), pow__12(s))
    elif n == 12:
        P10 = [22368256, 175627264, 222398464, 56520704, 2084864, 2048]
        return _div(pow__12(3.141592653589793) * c * evaluate_even_polynomial_7(P10, c), pow__13(s))
    elif n == 13:
        P11 = [-22368256, -795300864, -2868264960, -2174832640, -357888000, -8361984, -4096]
        return _div(pow__13(3.141592653589793) * evaluate_even_polynomial_8(P11, c), pow__14(s))
    elif n == 14:
        P12 = [1903757312, 21016670208, 41731645440, 20261765120, 2230947840, 33497088, 8192]
        return _div(pow__14(3.141592653589793) * c * evaluate_even_polynomial_8(P12, c), pow__15(s))
    elif n == 15:
        P13 = [-1903757312, -89702612992, -460858269696, -559148810240, -182172651520, -13754155008, -134094848, -16384]
        return _div(pow__15(3.141592653589793) * evaluate_even_polynomial_9(P13, c), pow__16(s))
    elif n == 16:
        P14 = [209865342976, 3099269660672, 8885192097792, 7048869314560, 1594922762240, 84134068224, 536608768, 32768]
        return _div(pow__16(3.141592653589793) * c * evaluate_even_polynomial_9(P14, c), pow__17(s))
    elif n == 17:
        P15 = [-209865342976, -12655654469632, -87815735738368, -155964390375424, -84842998005760, -13684856848384, -511780323328, -2146926592, -65536]
        return _div(pow__17(3.141592653589793) * evaluate_even_polynomial_10(P15, c), pow__18(s))
    elif n == 18:
        P16 = [29088885112832, 553753414467584, 2165206642589696, 2550316668551168, 985278548541440, 115620218667008, 3100738912256, 8588754944, 131072]
        return _div(pow__18(3.141592653589793) * c * evaluate_even_polynomial_10(P16, c), pow__19(s))
    elif n == 19:
        P17 = [-29088885112832, -2184860175433728, -19686087844429824, -48165109676113920, -39471306959486976, -11124607890751488, -965271355195392, -18733264797696, -34357248000, -262144]
        return _div(pow__19(3.141592653589793) * evaluate_even_polynomial_11(P17, c), pow__20(s))
    elif n == 20:
        P18 = [4951498053124096, 118071834535526400, 603968063567560704, 990081991141490688, 584901762421358592, 122829335169859584, 7984436548730880, 112949304754176, 137433710592, 524288]
        return _div(pow__20(3.141592653589793) * c * evaluate_even_polynomial_11(P18, c), pow__21(s))
    if (n & 0xffffffff)//2 > 1000000:
        return _raise_evaluation_error(function, "The value of n is so large that we're unable to compute the result in reasonable time, best guess is %1%", 0.0)
    l = None
    current_digits = 53
    if digits[0] != current_digits:
        _asg(table(), [[-1.0]*1 for _ in range(1)])
        digits[0] = current_digits
    index = n - 1
    if index >= _s32(len(table())):
        for i in range(_s32(len(table())) - 1, index):
            offset = i & 1
            sin_order = i + 2
            max_cos_order = sin_order - 1
            max_columns = _idiv(max_cos_order - offset, 2)
            next_offset = 0 if offset != 0 else 1
            next_max_columns = _idiv(max_cos_order + 1 - next_offset, 2)
            table().append([0.0]*((next_max_columns + 1) & 0xffffffffffffffff))
            for column in range(0, max_columns + 1):
                cos_order = 2 * column + offset
                table()[i + 1][_idiv(cos_order + 1, 2)] += _div(float(cos_order - sin_order) * table()[i][column], float(sin_order - 1))
                if cos_order != 0:
                    table()[i + 1][_idiv(cos_order - 1, 2)] += _div(float(-cos_order) * table()[i][column], float(sin_order - 1))
    sum_ = evaluate_even_polynomial((table()[index], 0), c, len(table()[index]))
    if (index & 1) != 0:
        sum_ *= c
    if sum_ == 0.0:
        return sum_
    power_terms = float(n) * _log(3.141592653589793)
    if s == 0.0:
        return sum_ * _raise_overflow_error(function, None)
    power_terms -= _log(abs(s)) * float(n + 1)
    power_terms += lgamma_4(float(n))
    power_terms += _log(abs(sum_))
    if power_terms > log_max_value():
        return sum_ * _raise_overflow_error(function, None)
    return _exp(power_terms) * float(-1 if s < 0.0 and (n + 1 & 1) != 0 else 1) * float(_sign(sum_))
def polygamma_imp(n, x):
    if n < 0:
        return _raise_domain_error(function_54(), 'Order must be >= 0, but got %1%', float(n))
    if x < 0.0:
        if _floor(x) == x:
            if (lltrunc_3(x) & 1) != 0:
                return _raise_overflow_error(function_54(), None)
            return _raise_pole_error(function_54(), 'Evaluation at negative integer %1%', x)
        z = 1.0 - x
        result = polygamma_imp(n, z) + 3.141592653589793 * poly_cot_pi(n, z, x, function_54())
        return -result if (n & 1) != 0 else result
    small_x_limit = min(_div(5.0, float(n)), 0.25)
    if x < small_x_limit:
        return polygamma_nearzero(n, x, function_54())
    if x > 6.0 + 4.0 * _f32(float(n)):
        return polygamma_atinfinityplus(n, x, function_54())
    if x == 1.0:
        return float(1 if (n & 1) != 0 else -1) * factorial(n & 0xffffffff) * zeta(float(n + 1))
    if x == 0.5:
        result2 = float(1 if (n & 1) != 0 else -1) * factorial(n & 0xffffffff) * zeta(float(n + 1))
        if abs(result2) >= _ldexp(1.7976931348623157e+308, -n - 1):
            return float(_sign(result2)) * _raise_overflow_error(function_54(), None)
        result2 *= _ldexp(1.0, n + 1) - 1.0
        return result2
    return polygamma_attransitionplus(n, x, function_54())

# names of other modules; imported last because the modules refer to each other
from ...special_functions.bernoulli import bernoulli_b2n
from ...special_functions.cos_pi import cos_pi
from ...special_functions.factorials import factorial
from ...special_functions.gamma import lgamma_4, lgamma_5
from ...special_functions.pow import pow__10, pow__11, pow__12, pow__13, pow__14, pow__15, pow__16, pow__17, pow__18, pow__19, pow__20, pow__21, pow__3, pow__4, pow__5, pow__6, pow__7, pow__8, pow__9
from ...special_functions.sin_pi import sin_pi
from ...special_functions.trunc import itrunc_3, lltrunc_3
from ...special_functions.zeta import zeta
from ...tools.precision import log_max_value
from ...tools.rational import evaluate_even_polynomial, evaluate_even_polynomial_10, evaluate_even_polynomial_11, evaluate_even_polynomial_3, evaluate_even_polynomial_4, evaluate_even_polynomial_5, evaluate_even_polynomial_6, evaluate_even_polynomial_7, evaluate_even_polynomial_8, evaluate_even_polynomial_9
