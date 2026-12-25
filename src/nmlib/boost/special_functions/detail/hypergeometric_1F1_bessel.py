"""hypergeometric_1F1_bessel

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_1F1_bessel.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _isfinite, _sign

def hypergeometric_1F1_is_tricomi_viable_positive_b(a, b, z):
    if z < b and a > -50.0:
        return False
    if b <= 100.0:
        return True
    x = _sqrt(abs(2.0 * z * b - 4.0 * a * z))
    v = b - 1.0
    return _log(_div(2.718281828459045 * x, 2.0 * v)) * v > log_min_value()
def arbitrary_small_value(target):
    return 1.0020841800044864e-292 * (target if abs(target) > 1.0 else 1.0)
class hypergeometric_1F1_AS_13_3_7_tricomi_series():
    _shared = ('pol',)
    def __init__(self, a, b, z):
        self.A_minus_2 = 1.0
        self.A_minus_1 = 0.0
        self.A = b/2.0
        self.mult = z/2.0
        self.term = 1.0
        self.b_minus_1_plus_n = b - 1.0
        self.bessel_arg = (b/2.0 - a) * z
        self.two_a_minus_b = 2.0 * a - b
        self.bessel_cache = [0.0]*64
        self.n = 2
        self.cache_offset = 0
        self.log_scale = 0
        self.term = _div(self.term, _pow(abs(self.bessel_arg), self.b_minus_1_plus_n/2.0))
        self.mult = _div(self.mult, _sqrt(abs(self.bessel_arg)))
        self.bessel_cache[63] = cyl_bessel_j(self.b_minus_1_plus_n - 1.0, 2.0 * _sqrt(self.bessel_arg)) if self.bessel_arg > 0.0 else cyl_bessel_i(self.b_minus_1_plus_n - 1.0, 2.0 * _sqrt(-self.bessel_arg))
        if abs(self.bessel_cache[63]) < 1.0020841800044864e-292:
            _raise_evaluation_error('hypergeometric_1F1_AS_13_3_7_tricomi_series<%1%>', 'Underflow in Bessel functions', self.bessel_cache[63])
            _fill((self.bessel_cache, 0), (self.bessel_cache, len(self.bessel_cache)), _nan)
            self.cache_offset = -64
            return
        if (abs(self.term * self.bessel_cache[63]) < 4.512985939662074e-277 or not _isfinite(self.term)) or False:
            self.term = (-_log(abs(self.bessel_arg)) * self.b_minus_1_plus_n)/2.0
            self.log_scale = lltrunc_3(self.term)
            self.term -= float(self.log_scale)
            self.term = _exp(self.term)
        else:
            self.log_scale = 0
        if not _isfinite(self.bessel_cache[63]):
            _raise_evaluation_error('hypergeometric_1F1_AS_13_3_7_tricomi_series<%1%>', 'Expected finite Bessel function result but got %1%', self.bessel_cache[63])
            _fill((self.bessel_cache, 0), (self.bessel_cache, len(self.bessel_cache)), _nan)
        self.cache_offset = -64
        self.refill_cache()
    def __call__(self):
        if self.n - 2 - self.cache_offset >= 64:
            self.refill_cache()
        result = self.A_minus_2 * self.term * self.bessel_cache[self.n - 2 - self.cache_offset]
        self.term *= self.mult
        self.n += 1
        A_next = _div((self.b_minus_1_plus_n + 2.0) * self.A_minus_1 + self.two_a_minus_b * self.A_minus_2, float(self.n))
        self.b_minus_1_plus_n += 1.0
        self.A_minus_2 = self.A_minus_1
        self.A_minus_1 = self.A
        self.A = A_next
        if self.A_minus_2 != 0.0:
            if self.n - 2 - self.cache_offset >= 64:
                self.refill_cache()
            result += self.A_minus_2 * self.term * self.bessel_cache[self.n - 2 - self.cache_offset]
        self.term *= self.mult
        self.n += 1
        A_next = _div((self.b_minus_1_plus_n + 2.0) * self.A_minus_1 + self.two_a_minus_b * self.A_minus_2, float(self.n))
        self.b_minus_1_plus_n += 1.0
        self.A_minus_2 = self.A_minus_1
        self.A_minus_1 = self.A
        self.A = A_next
        return result
    def scale(self):
        return self.log_scale
    def refill_cache(self):
        self.cache_offset += 64
        last_value = self.bessel_cache[-1]
        ratio = 0.0
        if self.bessel_arg > 0.0:
            if self.b_minus_1_plus_n > 0.0:
                i = bessel_j_backwards_iterator().init(self.b_minus_1_plus_n + 64.0 - 1.0, 2.0 * _sqrt(self.bessel_arg), arbitrary_small_value(last_value))
                j = 63
                while j >= 0:
                    self.bessel_cache[j] = i.op_mul()
                    if j < 62 and _div(1.7976931348623157e+308, abs(_div(64.0 * self.bessel_cache[j], self.bessel_cache[j + 1]))) < abs(self.bessel_cache[j]):
                        rescale = _pow(abs(_div(self.bessel_cache[j], self.bessel_cache[j + 1])), float(j + 1)) * 2.0
                        if not _isfinite(rescale):
                            rescale = 1.7976931348623157e+308
                        for k in range(j, 64):
                            self.bessel_cache[k] = _div(self.bessel_cache[k], rescale)
                        ti = bessel_j_backwards_iterator().init_2(self.b_minus_1_plus_n + float(j), 2.0 * _sqrt(self.bessel_arg), self.bessel_cache[j + 1], self.bessel_cache[j])
                        i = _cp(ti)
                    j -= 1
                    i.op_inc()
                ratio = _div(last_value, i.op_mul())
            else:
                self.bessel_cache[1] = cyl_bessel_j(self.b_minus_1_plus_n + 1.0, 2.0 * _sqrt(self.bessel_arg))
                self.bessel_cache[0] = _div(last_value + self.bessel_cache[1], _div(self.b_minus_1_plus_n, _sqrt(self.bessel_arg)))
                pos = 2
                while pos < 63 and self.b_minus_1_plus_n + float(pos) < 0.0:
                    self.bessel_cache[pos + 1] = cyl_bessel_j(self.b_minus_1_plus_n + float(pos) + 1.0, 2.0 * _sqrt(self.bessel_arg))
                    self.bessel_cache[pos] = _div(self.bessel_cache[pos - 1] + self.bessel_cache[pos + 1], _div(self.b_minus_1_plus_n + float(pos), _sqrt(self.bessel_arg)))
                    pos += 2
                if pos < 64:
                    i2 = bessel_j_backwards_iterator().init(self.b_minus_1_plus_n + 64.0 - 1.0, 2.0 * _sqrt(self.bessel_arg), arbitrary_small_value(self.bessel_cache[pos - 1]))
                    for loc in range(63, pos - 1, -1):
                        self.bessel_cache[loc] = i2.op_inc_2(0).op_mul()
                    ratio = _div(self.bessel_cache[pos - 1], i2.op_mul())
                    if abs(_div(self.bessel_cache[pos] * ratio, self.bessel_cache[pos - 1])) > 5.0:
                        ratio = _div(cyl_bessel_j(self.b_minus_1_plus_n + float(pos), 2.0 * _sqrt(self.bessel_arg)), self.bessel_cache[pos])
                    while pos < 64:
                        self.bessel_cache[(pos, pos := pos + 1)[0]] *= ratio
                ratio = 1.0
        else:
            if self.b_minus_1_plus_n > 0.0:
                i3 = bessel_i_backwards_iterator().init(self.b_minus_1_plus_n + 64.0 - 1.0, 2.0 * _sqrt(-self.bessel_arg), arbitrary_small_value(last_value))
                j2 = 63
                while j2 >= 0:
                    self.bessel_cache[j2] = i3.op_mul()
                    if j2 < 62 and _div(1.7976931348623157e+308, abs(_div(64.0 * self.bessel_cache[j2], self.bessel_cache[j2 + 1]))) < abs(self.bessel_cache[j2]):
                        rescale2 = _pow(abs(_div(self.bessel_cache[j2], self.bessel_cache[j2 + 1])), float(j2 + 1)) * 2.0
                        if not _isfinite(rescale2):
                            rescale2 = 1.7976931348623157e+308
                        for k2 in range(j2, 64):
                            self.bessel_cache[k2] = _div(self.bessel_cache[k2], rescale2)
                        i3 = bessel_i_backwards_iterator().init_2(self.b_minus_1_plus_n + float(j2), 2.0 * _sqrt(-self.bessel_arg), self.bessel_cache[j2 + 1], self.bessel_cache[j2])
                    j2 -= 1
                    i3.op_inc()
                ratio = _div(last_value, i3.op_mul())
            else:
                i4 = bessel_i_forwards_iterator(self.b_minus_1_plus_n, 2.0 * _sqrt(-self.bessel_arg))
                pos2 = 0
                while pos2 < 64 and self.b_minus_1_plus_n + float(pos2) < 0.5:
                    self.bessel_cache[(pos2, pos2 := pos2 + 1)[0]] = i4.op_inc_2(0).op_mul()
                if pos2 < 64:
                    i2_2 = bessel_i_backwards_iterator().init(self.b_minus_1_plus_n + 64.0 - 1.0, 2.0 * _sqrt(-self.bessel_arg), arbitrary_small_value(last_value))
                    for loc2 in range(63, pos2 - 1, -1):
                        self.bessel_cache[loc2] = i2_2.op_inc_2(0).op_mul()
                    ratio = _div(self.bessel_cache[pos2 - 1], i2_2.op_mul())
                    while pos2 < 64:
                        self.bessel_cache[(pos2, pos2 := pos2 + 1)[0]] *= ratio
                ratio = 1.0
        if ratio != 1.0:
            j3 = (self.bessel_cache, 0)
            while not _peq(j3, (self.bessel_cache, len(self.bessel_cache))):
                j3[0][j3[1]] *= ratio
                j3 = (j3[0], j3[1] + 1)
        if abs(_div(self.bessel_cache[0], last_value)) > 5.0:
            ratio = _div(cyl_bessel_i(self.b_minus_1_plus_n, 2.0 * _sqrt(-self.bessel_arg)) if self.bessel_arg < 0.0 else cyl_bessel_j(self.b_minus_1_plus_n, 2.0 * _sqrt(self.bessel_arg)), self.bessel_cache[0])
            if ratio != 1.0:
                j4 = (self.bessel_cache, 0)
                while not _peq(j4, (self.bessel_cache, len(self.bessel_cache))):
                    j4[0][j4[1]] *= ratio
                    j4 = (j4[0], j4[1] + 1)
def hypergeometric_1F1_AS_13_3_7_tricomi(a, b, z, log_scale):
    prefix = 0.0
    prefix_sgn = [0]
    use_logs = False
    scale = 0
    if b == 2.0 * a:
        return hypergeometric_1F1_divergent_fallback(a, b, z, log_scale)
    try:
        prefix = tgamma_5(b)
        prefix *= _exp(z/2.0)
    except _runtime_error:
        use_logs = True
    if ((use_logs or prefix == 0.0) or not _isfinite(prefix)) or False:
        use_logs = True
        prefix = lgamma(b, (prefix_sgn, 0)) + z/2.0
        scale = lltrunc_3(prefix)
        log_scale[0][log_scale[1]] += scale
        prefix -= float(scale)
    result = 0.0
    max_iter = [1000000]
    retry = False
    series_scale = 0
    try:
        s = hypergeometric_1F1_AS_13_3_7_tricomi_series(a, b, z)
        series_scale = s.scale()
        log_scale[0][log_scale[1]] += s.scale()
        try:
            norm = [0.0]
            result = 0.0
            if a < 0.0 and b < 0.0:
                result = checked_sum_series(s, 2.220446049250313e-16, (max_iter, 0), result, (norm, 0))
            else:
                result = sum_series_12(s, 2.220446049250313e-16, (max_iter, 0), result)
            if (not _isfinite(result) or result == 0.0) or False:
                retry = True
            if _div(norm[0], abs(result)) > 67108864.0:
                retry = True
        except _overflow_error:
            retry = True
        except _evaluation_error:
            retry = True
    except _overflow_error:
        log_scale[0][log_scale[1]] -= scale
        return hypergeometric_1F1_divergent_fallback(a, b, z, log_scale)
    except _evaluation_error:
        log_scale[0][log_scale[1]] -= scale
        return hypergeometric_1F1_divergent_fallback(a, b, z, log_scale)
    if retry:
        log_scale[0][log_scale[1]] -= scale
        log_scale[0][log_scale[1]] -= series_scale
        return hypergeometric_1F1_divergent_fallback(a, b, z, log_scale)
    check_series_iterations('boost::math::hypergeometric_1F1_AS_13_3_7<%1%>(%1%,%1%,%1%)', max_iter[0])
    if use_logs:
        sgn = _sign(result)
        prefix += _log(abs(result))
        result = float(sgn * prefix_sgn[0]) * _exp(prefix)
    else:
        if (abs(result) > 1.0 and abs(prefix) > 1.0) and _div(1.7976931348623157e+308, abs(result)) < abs(prefix):
            scale = lltrunc_3(log_max_value()) - 10
            log_scale[0][log_scale[1]] += scale
            result = _div(result, _exp(float(scale)))
        result *= prefix
    return result
class cyl_bessel_i_large_x_sum():
    def __init__(self, v_, x):
        self.v = v_
        self.z = x
        self.term = 1.0
        self.k = 0
    def __call__(self):
        result = self.term
        self.k += 1
        self.term *= _div(-(4.0 * self.v * self.v - float((2 * self.k - 1) * (2 * self.k - 1))), float(8 * self.k) * self.z)
        return result
def cyl_bessel_i_large_x_scaled(v, x, log_scaling):
    s = cyl_bessel_i_large_x_sum(v, x)
    max_iter = [1000000]
    result = sum_series_39(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::cyl_bessel_i_large_x<%1%>(%1%,%1%)', max_iter[0])
    scale = lltrunc_3(x)
    log_scaling[0][log_scaling[1]] += scale
    return _div(result * _exp(x - float(scale)), _sqrt(6.283185307179586 * x))
class hypergeometric_1F1_AS_13_3_6_series():
    _shared = ('pol',)
    def __init__(self, a, b, z, b_minus_a_):
        self.b_minus_a = b_minus_a_
        self.half_z = z/2.0
        self.poch_1 = 2.0 * b_minus_a_ - 1.0
        self.poch_2 = b_minus_a_ - a
        self.b_poch = b
        self.term = 1.0
        self.last_result = 1.0
        self.sign = 1
        self.n = 0
        self.cache_offset = -64
        self.scale = 0
        self.bessel_i_cache = [0.0]*64
        self.normalise_on_first = False
        v = b_minus_a_ - 0.5
        self.normalise_on_first = not (v < 0.0 and _floor(-v) != 2.0 * _floor((-v)/2.0))
        if not self.normalise_on_first:
            v -= 1.0
        self.bessel_i_cache[63] = cyl_bessel_i_large_x_scaled(v, self.half_z, (self.__dict__, 'scale')) if self.half_z > log_max_value() else cyl_bessel_i(v, self.half_z)
        self.refill_cache()
    def __call__(self):
        if self.n - self.cache_offset >= 64:
            self.refill_cache()
        result = self.term * (self.b_minus_a - 0.5 + float(self.n)) * float(self.sign) * self.bessel_i_cache[self.n - self.cache_offset]
        self.n += 1
        self.term *= self.poch_1
        self.poch_1 = 2.0 * self.b_minus_a if self.n == 1 else self.poch_1 + 1.0
        self.term *= self.poch_2
        self.poch_2 += 1.0
        self.term = _div(self.term, float(self.n))
        self.term = _div(self.term, self.b_poch)
        self.b_poch += 1.0
        self.sign = -self.sign
        if abs(result) > abs(self.last_result) and self.n > 100:
            return 0.0
        self.last_result = result
        return result
    def scaling(self):
        return self.scale
    def refill_cache(self):
        self.cache_offset += 64
        last_value = self.bessel_i_cache[-1]
        v = self.b_minus_a - 0.5
        i = bessel_i_backwards_iterator().init_3(v, self.half_z, (2.2250738585072014e-308 * (last_value if abs(last_value) > 1.0 else 1.0))/2.220446049250313e-16, recurrence_offset(self.cache_offset + 64 - 1))
        j = 63
        while j >= 0:
            self.bessel_i_cache[j] = i.op_mul()
            if (j < 62 and self.bessel_i_cache[j + 1] != 0.0) and _div(1.7976931348623157e+308, abs(_div(64.0 * self.bessel_i_cache[j], self.bessel_i_cache[j + 1]))) < abs(self.bessel_i_cache[j]):
                rescale = _pow(abs(_div(self.bessel_i_cache[j], self.bessel_i_cache[j + 1])), float(j + 1)) * 2.0
                if rescale > 1.7976931348623157e+308:
                    rescale = 1.7976931348623157e+308
                for k in range(j, 64):
                    self.bessel_i_cache[k] = _div(self.bessel_i_cache[k], rescale)
                i = bessel_i_backwards_iterator().init_4(v, self.half_z, self.bessel_i_cache[j + 1], self.bessel_i_cache[j], recurrence_offset(self.cache_offset + j))
            j -= 1
            i.op_inc()
        ratio = _div(last_value, self.bessel_i_cache[0]) if self.normalise_on_first and self.cache_offset == 0 else _div(last_value, i.op_mul())
        j2 = (self.bessel_i_cache, 0)
        while not _peq(j2, (self.bessel_i_cache, len(self.bessel_i_cache))):
            j2[0][j2[1]] *= ratio
            j2 = (j2[0], j2[1] + 1)
def hypergeometric_1F1_AS_13_3_6(a, b, z, b_minus_a, log_scaling):
    if b_minus_a == 0.0:
        scale = lltrunc_2(z)
        log_scaling[0][log_scaling[1]] += scale
        return _exp(z - float(scale))
    s = hypergeometric_1F1_AS_13_3_6_series(a, b, z, b_minus_a)
    max_iter = [1000000]
    result = sum_series_36(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::hypergeometric_1F1_AS_13_3_6<%1%>(%1%,%1%,%1%)', max_iter[0])
    result *= tgamma_5(b_minus_a - 0.5) * _pow(z/4.0, -b_minus_a + 0.5)
    scale2 = lltrunc_3(z/2.0)
    log_scaling[0][log_scaling[1]] += scale2
    log_scaling[0][log_scaling[1]] += s.scaling()
    result *= _exp(z/2.0 - float(scale2))
    return result

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.bessel import cyl_bessel_i, cyl_bessel_j
from ...special_functions.bessel_iterators import bessel_i_backwards_iterator, bessel_i_forwards_iterator, bessel_j_backwards_iterator
from ...special_functions.gamma import lgamma, tgamma_5
from ...special_functions.hypergeometric_1F1 import hypergeometric_1F1_divergent_fallback
from ...special_functions.trunc import lltrunc_2, lltrunc_3
from ...tools.precision import log_max_value, log_min_value
from ...tools.recurrence import recurrence_offset
from ...tools.series import checked_sum_series, sum_series_12, sum_series_36, sum_series_39
