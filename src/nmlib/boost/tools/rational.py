"""rational

(C) Copyright John Maddock 2006.

Translated from boost/math/tools/rational.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def evaluate_polynomial_c_imp_26(a, val):
    return evaluate_polynomial(a, val, 22)
def evaluate_polynomial(poly, z, count):
    sum_ = poly[0][poly[1] + (count - 1)]
    for i in range(_s32(count) - 2, 0 - 1, -1):
        sum_ *= z
        sum_ += poly[0][poly[1] + i]
    return sum_
def evaluate_polynomial_2(poly, z, count):
    sum_ = float(poly[0][poly[1] + (count - 1)])
    for i in range(_s32(count) - 2, 0 - 1, -1):
        sum_ *= z
        sum_ += float(poly[0][poly[1] + i])
    return sum_
def evaluate_polynomial_3(a, val):
    return evaluate_polynomial_c_imp_6((a, 0), val)
def evaluate_polynomial_4(a, val):
    return evaluate_polynomial_c_imp_8((a, 0), val)
def evaluate_polynomial_5(a, val):
    return evaluate_polynomial_c_imp_10((a, 0), val)
def evaluate_polynomial_6(a, val):
    return evaluate_polynomial_c_imp_12((a, 0), val)
def evaluate_polynomial_7(a, val):
    return evaluate_polynomial_c_imp_16((a, 0), val)
def evaluate_polynomial_8(a, val):
    return evaluate_polynomial_c_imp_14((a, 0), val)
def evaluate_polynomial_9(a, val):
    return evaluate_polynomial_c_imp_18((a, 0), val)
def evaluate_polynomial_10(a, val):
    return evaluate_polynomial_c_imp_19((a, 0), val)
def evaluate_polynomial_11(a, val):
    return evaluate_polynomial_c_imp_20((a, 0), val)
def evaluate_polynomial_12(a, val):
    return evaluate_polynomial_c_imp_21((a, 0), val)
def evaluate_polynomial_13(a, val):
    return evaluate_polynomial_c_imp_22((a, 0), val)
def evaluate_polynomial_14(a, val):
    return evaluate_polynomial_c_imp_24((a, 0), val)
def evaluate_polynomial_15(a, val):
    return evaluate_polynomial_c_imp_25((a, 0), val)
def evaluate_polynomial_16(a, val):
    return evaluate_polynomial_c_imp_23((a, 0), val)
def evaluate_polynomial_17(a, val):
    return evaluate_polynomial_c_imp_4((a, 0), val)
def evaluate_polynomial_18(a, val):
    return evaluate_polynomial_c_imp_2((a, 0), val)
def evaluate_polynomial_19(a, val):
    return evaluate_polynomial_c_imp((a, 0), val)
def evaluate_polynomial_20(a, val):
    return evaluate_polynomial_c_imp_3((a, 0), val)
def evaluate_polynomial_21(a, val):
    return evaluate_polynomial_c_imp_5((a, 0), val)
def evaluate_polynomial_22(a, val):
    return evaluate_polynomial_c_imp_7((a, 0), val)
def evaluate_polynomial_23(a, val):
    return evaluate_polynomial_c_imp_9((a, 0), val)
def evaluate_polynomial_24(a, val):
    return evaluate_polynomial_c_imp_11((a, 0), val)
def evaluate_polynomial_25(a, val):
    return evaluate_polynomial_c_imp_13((a, 0), val)
def evaluate_polynomial_26(a, val):
    return evaluate_polynomial_c_imp_15((a, 0), val)
def evaluate_polynomial_27(a, val):
    return evaluate_polynomial_c_imp_17((a, 0), val)
def evaluate_polynomial_28(a, val):
    return evaluate_polynomial_c_imp_26((a, 0), val)
def evaluate_even_polynomial(poly, z, count):
    return evaluate_polynomial(poly, z * z, count)
def evaluate_even_polynomial_2(poly, z, count):
    return evaluate_polynomial_2(poly, z * z, count)
def evaluate_even_polynomial_3(a, z):
    return evaluate_polynomial_19(a, z * z)
def evaluate_even_polynomial_4(a, z):
    return evaluate_polynomial_20(a, z * z)
def evaluate_even_polynomial_5(a, z):
    return evaluate_polynomial_21(a, z * z)
def evaluate_even_polynomial_6(a, z):
    return evaluate_polynomial_22(a, z * z)
def evaluate_even_polynomial_7(a, z):
    return evaluate_polynomial_23(a, z * z)
def evaluate_even_polynomial_8(a, z):
    return evaluate_polynomial_24(a, z * z)
def evaluate_even_polynomial_9(a, z):
    return evaluate_polynomial_25(a, z * z)
def evaluate_even_polynomial_10(a, z):
    return evaluate_polynomial_26(a, z * z)
def evaluate_even_polynomial_11(a, z):
    return evaluate_polynomial_27(a, z * z)
def evaluate_odd_polynomial(a, z):
    return a[0] + z * evaluate_polynomial_c_imp_16(_padd((a, 0), 1), z * z)
def evaluate_rational(a, b, z):
    return evaluate_rational_c_imp_4((a, 0), (b, 0), z)
def evaluate_rational_2(a, b, z):
    return evaluate_rational_c_imp_5((a, 0), (b, 0), z)
def evaluate_rational_3(a, b, z):
    return evaluate_rational_c_imp_6((a, 0), (b, 0), z)
def evaluate_rational_4(a, b, z):
    return evaluate_rational_c_imp_2((a, 0), (b, 0), z)
def evaluate_rational_5(a, b, z):
    return evaluate_rational_c_imp_3((a, 0), (b, 0), z)
def evaluate_rational_6(a, b, z):
    return evaluate_rational_c_imp_7((a, 0), (b, 0), z)
def evaluate_rational_7(a, b, z):
    return evaluate_rational_c_imp((a, 0), (b, 0), z)

# names of other modules; imported last because the modules refer to each other
from ..tools.detail.polynomial_horner3_20 import evaluate_polynomial_c_imp, evaluate_polynomial_c_imp_10, evaluate_polynomial_c_imp_11, evaluate_polynomial_c_imp_12, evaluate_polynomial_c_imp_13, evaluate_polynomial_c_imp_14, evaluate_polynomial_c_imp_15, evaluate_polynomial_c_imp_16, evaluate_polynomial_c_imp_17, evaluate_polynomial_c_imp_18, evaluate_polynomial_c_imp_19, evaluate_polynomial_c_imp_2, evaluate_polynomial_c_imp_20, evaluate_polynomial_c_imp_21, evaluate_polynomial_c_imp_22, evaluate_polynomial_c_imp_23, evaluate_polynomial_c_imp_24, evaluate_polynomial_c_imp_25, evaluate_polynomial_c_imp_3, evaluate_polynomial_c_imp_4, evaluate_polynomial_c_imp_5, evaluate_polynomial_c_imp_6, evaluate_polynomial_c_imp_7, evaluate_polynomial_c_imp_8, evaluate_polynomial_c_imp_9
from ..tools.detail.rational_horner3_20 import evaluate_rational_c_imp, evaluate_rational_c_imp_2, evaluate_rational_c_imp_3, evaluate_rational_c_imp_4, evaluate_rational_c_imp_5, evaluate_rational_c_imp_6, evaluate_rational_c_imp_7
