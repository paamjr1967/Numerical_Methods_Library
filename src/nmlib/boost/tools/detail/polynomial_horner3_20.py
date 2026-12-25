"""polynomial_horner3_20

(C) Copyright John Maddock 2007.

Translated from boost/math/tools/detail/polynomial_horner3_20.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def evaluate_polynomial_c_imp(a, x):
    return float(a[0][a[1] + 1]) * x + float(a[0][a[1]])
def evaluate_polynomial_c_imp_2(a, x):
    return (a[0][a[1] + 2] * x + a[0][a[1] + 1]) * x + a[0][a[1]]
def evaluate_polynomial_c_imp_3(a, x):
    return (float(a[0][a[1] + 2]) * x + float(a[0][a[1] + 1])) * x + float(a[0][a[1]])
def evaluate_polynomial_c_imp_4(a, x):
    return ((a[0][a[1] + 3] * x + a[0][a[1] + 2]) * x + a[0][a[1] + 1]) * x + a[0][a[1]]
def evaluate_polynomial_c_imp_5(a, x):
    return ((float(a[0][a[1] + 3]) * x + float(a[0][a[1] + 2])) * x + float(a[0][a[1] + 1])) * x + float(a[0][a[1]])
def evaluate_polynomial_c_imp_6(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 4] * x2 + a[0][a[1] + 2]
    t[1] = a[0][a[1] + 3] * x2 + a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_7(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = float(a[0][a[1] + 4]) * x2 + float(a[0][a[1] + 2])
    t[1] = float(a[0][a[1] + 3]) * x2 + float(a[0][a[1] + 1])
    t[0] *= x2
    t[0] += float(a[0][a[1]])
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_8(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 5] * x2 + a[0][a[1] + 3]
    t[1] = a[0][a[1] + 4] * x2 + a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_9(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = float(a[0][a[1] + 5]) * x2 + float(a[0][a[1] + 3])
    t[1] = float(a[0][a[1] + 4]) * x2 + float(a[0][a[1] + 2])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 1])
    t[1] += float(a[0][a[1]])
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_10(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 6] * x2 + a[0][a[1] + 4]
    t[1] = a[0][a[1] + 5] * x2 + a[0][a[1] + 3]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 2]
    t[1] += a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_11(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = float(a[0][a[1] + 6]) * x2 + float(a[0][a[1] + 4])
    t[1] = float(a[0][a[1] + 5]) * x2 + float(a[0][a[1] + 3])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 2])
    t[1] += float(a[0][a[1] + 1])
    t[0] *= x2
    t[0] += float(a[0][a[1]])
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_12(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 7] * x2 + a[0][a[1] + 5]
    t[1] = a[0][a[1] + 6] * x2 + a[0][a[1] + 4]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 3]
    t[1] += a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_13(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = float(a[0][a[1] + 7]) * x2 + float(a[0][a[1] + 5])
    t[1] = float(a[0][a[1] + 6]) * x2 + float(a[0][a[1] + 4])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 3])
    t[1] += float(a[0][a[1] + 2])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 1])
    t[1] += float(a[0][a[1]])
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_14(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 8] * x2 + a[0][a[1] + 6]
    t[1] = a[0][a[1] + 7] * x2 + a[0][a[1] + 5]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 4]
    t[1] += a[0][a[1] + 3]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 2]
    t[1] += a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_15(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = float(a[0][a[1] + 8]) * x2 + float(a[0][a[1] + 6])
    t[1] = float(a[0][a[1] + 7]) * x2 + float(a[0][a[1] + 5])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 4])
    t[1] += float(a[0][a[1] + 3])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 2])
    t[1] += float(a[0][a[1] + 1])
    t[0] *= x2
    t[0] += float(a[0][a[1]])
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_16(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 9] * x2 + a[0][a[1] + 7]
    t[1] = a[0][a[1] + 8] * x2 + a[0][a[1] + 6]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 5]
    t[1] += a[0][a[1] + 4]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 3]
    t[1] += a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_17(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = float(a[0][a[1] + 9]) * x2 + float(a[0][a[1] + 7])
    t[1] = float(a[0][a[1] + 8]) * x2 + float(a[0][a[1] + 6])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 5])
    t[1] += float(a[0][a[1] + 4])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 3])
    t[1] += float(a[0][a[1] + 2])
    t[0] *= x2
    t[1] *= x2
    t[0] += float(a[0][a[1] + 1])
    t[1] += float(a[0][a[1]])
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_18(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 10] * x2 + a[0][a[1] + 8]
    t[1] = a[0][a[1] + 9] * x2 + a[0][a[1] + 7]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 6]
    t[1] += a[0][a[1] + 5]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 4]
    t[1] += a[0][a[1] + 3]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 2]
    t[1] += a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_19(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 11] * x2 + a[0][a[1] + 9]
    t[1] = a[0][a[1] + 10] * x2 + a[0][a[1] + 8]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 7]
    t[1] += a[0][a[1] + 6]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 5]
    t[1] += a[0][a[1] + 4]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 3]
    t[1] += a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_20(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 12] * x2 + a[0][a[1] + 10]
    t[1] = a[0][a[1] + 11] * x2 + a[0][a[1] + 9]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 8]
    t[1] += a[0][a[1] + 7]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 6]
    t[1] += a[0][a[1] + 5]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 4]
    t[1] += a[0][a[1] + 3]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 2]
    t[1] += a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_21(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 13] * x2 + a[0][a[1] + 11]
    t[1] = a[0][a[1] + 12] * x2 + a[0][a[1] + 10]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 9]
    t[1] += a[0][a[1] + 8]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 7]
    t[1] += a[0][a[1] + 6]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 5]
    t[1] += a[0][a[1] + 4]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 3]
    t[1] += a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_22(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 14] * x2 + a[0][a[1] + 12]
    t[1] = a[0][a[1] + 13] * x2 + a[0][a[1] + 11]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 10]
    t[1] += a[0][a[1] + 9]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 8]
    t[1] += a[0][a[1] + 7]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 6]
    t[1] += a[0][a[1] + 5]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 4]
    t[1] += a[0][a[1] + 3]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 2]
    t[1] += a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_23(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 15] * x2 + a[0][a[1] + 13]
    t[1] = a[0][a[1] + 14] * x2 + a[0][a[1] + 12]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 11]
    t[1] += a[0][a[1] + 10]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 9]
    t[1] += a[0][a[1] + 8]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 7]
    t[1] += a[0][a[1] + 6]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 5]
    t[1] += a[0][a[1] + 4]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 3]
    t[1] += a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_24(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 16] * x2 + a[0][a[1] + 14]
    t[1] = a[0][a[1] + 15] * x2 + a[0][a[1] + 13]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 12]
    t[1] += a[0][a[1] + 11]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 10]
    t[1] += a[0][a[1] + 9]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 8]
    t[1] += a[0][a[1] + 7]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 6]
    t[1] += a[0][a[1] + 5]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 4]
    t[1] += a[0][a[1] + 3]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 2]
    t[1] += a[0][a[1] + 1]
    t[0] *= x2
    t[0] += a[0][a[1]]
    t[1] *= x
    return t[0] + t[1]
def evaluate_polynomial_c_imp_25(a, x):
    x2 = x * x
    t = [0.0]*2
    t[0] = a[0][a[1] + 19] * x2 + a[0][a[1] + 17]
    t[1] = a[0][a[1] + 18] * x2 + a[0][a[1] + 16]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 15]
    t[1] += a[0][a[1] + 14]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 13]
    t[1] += a[0][a[1] + 12]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 11]
    t[1] += a[0][a[1] + 10]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 9]
    t[1] += a[0][a[1] + 8]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 7]
    t[1] += a[0][a[1] + 6]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 5]
    t[1] += a[0][a[1] + 4]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 3]
    t[1] += a[0][a[1] + 2]
    t[0] *= x2
    t[1] *= x2
    t[0] += a[0][a[1] + 1]
    t[1] += a[0][a[1]]
    t[0] *= x
    return t[0] + t[1]
