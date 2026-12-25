"""hypergeometric_1F1_recurrence

Copyright 2014 Anton Bikineev
Copyright 2014 Christopher Kormanyos
Copyright 2014 John Maddock
Copyright 2014 Paul Bristow

Translated from boost/math/special_functions/detail/hypergeometric_1F1_recurrence.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

class hypergeometric_1F1_recurrence_a_coefficients():
    def __init__(self, a_, b_, z_):
        self.a = a_
        self.b = b_
        self.z = z_
    def __call__(self, i):
        ai = self.a + float(i)
        an = self.b - ai
        bn = 2.0 * ai - self.b + self.z
        cn = -ai
        return [an, bn, cn]
class hypergeometric_1F1_recurrence_b_coefficients():
    def __init__(self):
        self.a = 0.0
        self.b = 0.0
        self.z = 0.0
    def init(self, a_, b_, z_):
        self.a = a_
        self.b = b_
        self.z = z_
        return self
    def __call__(self, i):
        bi = self.b + float(i)
        an = bi * (bi - 1.0)
        bn = bi * (1.0 - bi - self.z)
        cn = self.z * (bi - self.a)
        return [an, bn, cn]
class hypergeometric_1F1_recurrence_small_b_coefficients():
    def __init__(self, a_, b_, z_, N_):
        self.a = a_
        self.b = b_
        self.z = z_
        self.N = N_
    def __call__(self, i):
        bi = self.b + float(i + self.N)
        bi_minus_1 = self.b + float(i + self.N - 1)
        an = bi * bi_minus_1
        bn = bi * (-bi_minus_1 - self.z)
        cn = self.z * (bi - self.a)
        return [an, bn, cn]
class hypergeometric_1F1_recurrence_a_and_b_coefficients():
    def __init__(self):
        self.a = 0.0
        self.b = 0.0
        self.z = 0.0
        self.offset = 0
    def init(self, a_, b_, z_, offset_):
        self.a = a_
        self.b = b_
        self.z = z_
        self.offset = offset_
        return self
    def __call__(self, i):
        ai = self.a + float(self.offset + i)
        bi = self.b + float(self.offset + i)
        an = bi * (self.b + float(self.offset + i - 1))
        bn = bi * (self.z - (self.b + float(self.offset + i - 1)))
        cn = -ai * self.z
        return [an, bn, cn]
def hypergeometric_1F1_backward_recurrence_for_negative_a(a, b, z, function, log_scaling):
    integer_part = [0]
    ak = modf_2(a, (integer_part, 0))
    if 0.0 != ak:
        ak += 2.0
        integer_part[0] -= 2
    if ak - 1.0 == b:
        ak -= 1.0
        integer_part[0] += 1
    if -integer_part[0] > 1000000:
        return _raise_evaluation_error(function, '1F1 arguments sit in a range with a so negative that we have no evaluation method, got a = %1%', _nan)
    first = 0.0
    second = 0.0
    if ak == 0.0:
        first = 1.0
        ak -= 1.0
        second = 1.0 - _div(z, b)
        if abs(second) < 0.5:
            second = _div(b - z, b)
    else:
        scaling1 = [0]
        scaling2 = [0]
        first = hypergeometric_1F1_imp(ak, b, z, (scaling1, 0))
        ak -= 1.0
        second = hypergeometric_1F1_imp(ak, b, z, (scaling2, 0))
        if scaling1[0] != scaling2[0]:
            second *= _exp(float(scaling2[0] - scaling1[0]))
        log_scaling[0][log_scaling[1]] += scaling1[0]
    integer_part[0] += 1
    s = hypergeometric_1F1_recurrence_a_coefficients(ak, b, z)
    return apply_recurrence_relation_backward_2(s, abs(integer_part[0]) & 0xffffffff, first, second, log_scaling, None)
def hypergeometric_1F1_backwards_recursion_on_b_for_negative_a(a, b, z, _a, log_scaling):
    b_shift = itrunc_3(z - b) + 2
    a_shift = itrunc_3(-a)
    if a + float(a_shift) != 0.0:
        a_shift += 2
    if b_shift > 1000000:
        return hypergeometric_1F1_checked_series_impl(a, b, z, log_scaling)
    if a_shift > 1000000:
        return hypergeometric_1F1_checked_series_impl(a, b, z, log_scaling)
    a_b_shift = itrunc_3(b + float(b_shift)) if b < 0.0 else b_shift
    leading_a_shift = min(3, a_shift)
    if a_b_shift > a_shift - 3:
        a_b_shift = 0 if a_shift < 3 else a_shift - 3
    else:
        leading_a_shift = a_shift - a_b_shift
    trailing_b_shift = b_shift - a_b_shift
    if a_b_shift < 5:
        if a_b_shift > 0:
            leading_a_shift += a_b_shift
            trailing_b_shift += a_b_shift
        a_b_shift = 0
        leading_a_shift -= 1
    if (trailing_b_shift == 0 and abs(b) < 0.5) and a_b_shift != 0:
        diff = min(a_b_shift, 3)
        a_b_shift -= diff
        leading_a_shift += diff
        trailing_b_shift += diff
    first = [0.0]
    second = 0.0
    scale1 = [0]
    scale2 = [0]
    first[0] = hypergeometric_1F1_imp(a + float(a_shift), b + float(b_shift), z, (scale1, 0))
    second = hypergeometric_1F1_imp(a + float(a_shift) - 1.0, b + float(b_shift), z, (scale2, 0))
    if scale1[0] != scale2[0]:
        second *= _exp(float(scale2[0] - scale1[0]))
    log_scaling[0][log_scaling[1]] += scale1[0]
    second = apply_recurrence_relation_backward_2(hypergeometric_1F1_recurrence_a_coefficients(a + float(a_shift) - 1.0, b + float(b_shift), z), leading_a_shift & 0xffffffff, first[0], second, log_scaling, (first, 0))
    if a_b_shift != 0:
        la = a + float(a_shift) - float(leading_a_shift) - 1.0
        lb = b + float(b_shift)
        second = _div((1.0 + la - lb) * second - la * first[0], 1.0 - lb)
        second = apply_recurrence_relation_backward_3(hypergeometric_1F1_recurrence_a_and_b_coefficients().init(a, b + float(b_shift) - float(a_b_shift), z, a_b_shift - 1), (a_b_shift - 1) & 0xffffffff, first[0], second, log_scaling, (first, 0))
        lb2 = b + float(trailing_b_shift) + 1.0
        first[0] = _div(second * (lb2 - 1.0) - a * first[0], -(1.0 + a - lb2))
    else:
        third = _div(-(second * (1.0 + a - b - float(b_shift)) - first[0] * a), b + float(b_shift) - 1.0)
        first[0], second = second, first[0]
        second, third = third, second
        trailing_b_shift -= 1
    if trailing_b_shift != 0:
        second = apply_recurrence_relation_backward(hypergeometric_1F1_recurrence_small_b_coefficients(a, b, z, trailing_b_shift), trailing_b_shift & 0xffffffff, first[0], second, log_scaling, None)
    return second

# names of other modules; imported last because the modules refer to each other
from ...special_functions.detail.hypergeometric_pFq_checked_series import hypergeometric_1F1_checked_series_impl
from ...special_functions.hypergeometric_1F1 import hypergeometric_1F1_imp
from ...special_functions.modf import modf_2
from ...special_functions.trunc import itrunc_3
from ...tools.recurrence import apply_recurrence_relation_backward, apply_recurrence_relation_backward_2, apply_recurrence_relation_backward_3
