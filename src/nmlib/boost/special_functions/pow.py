"""pow

(C) Copyright Bruno Lalande 2008.
(C) Copyright Matt Borland 2024.

Translated from boost/math/special_functions/pow.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def positive_power_result(base):
    power = positive_power_result_10(base)
    return power * power
def positive_power_result_2(base):
    power = positive_power_result_11(base)
    return power * power
def positive_power_result_3(base):
    power = positive_power_result(base)
    return power * power
def positive_power_result_4(base):
    power = positive_power_result_12(base)
    return power * power
def positive_power_result_5(base):
    power = positive_power_result_2(base)
    return power * power
def positive_power_result_6(base):
    power = positive_power_result_13(base)
    return power * power
def positive_power_result_7(base):
    power = positive_power_result_3(base)
    return power * power
def positive_power_result_8(base):
    power = positive_power_result_14(base)
    return power * power
def positive_power_result_9(base):
    power = positive_power_result_4(base)
    return power * power
def positive_power_result_10(base):
    power = positive_power_result_21(base)
    return power * power
def positive_power_result_11(base):
    power = positive_power_result_21(base)
    return base * power * power
def positive_power_result_12(base):
    power = positive_power_result_10(base)
    return base * power * power
def positive_power_result_13(base):
    power = positive_power_result_11(base)
    return base * power * power
def positive_power_result_14(base):
    power = positive_power_result(base)
    return base * power * power
def positive_power_result_15(base):
    power = positive_power_result_12(base)
    return base * power * power
def positive_power_result_16(base):
    power = positive_power_result_2(base)
    return base * power * power
def positive_power_result_17(base):
    power = positive_power_result_13(base)
    return base * power * power
def positive_power_result_18(base):
    power = positive_power_result_3(base)
    return base * power * power
def positive_power_result_19(base):
    power = positive_power_result_14(base)
    return base * power * power
def positive_power_result_20(base):
    power = positive_power_result_4(base)
    return base * power * power
def positive_power_result_21(base):
    return base
def power_if_positive_result(base):
    return positive_power_result_11(base)
def power_if_positive_result_2(base):
    return positive_power_result(base)
def power_if_positive_result_3(base):
    return positive_power_result_12(base)
def power_if_positive_result_4(base):
    return positive_power_result_2(base)
def power_if_positive_result_5(base):
    return positive_power_result_13(base)
def power_if_positive_result_6(base):
    return positive_power_result_3(base)
def power_if_positive_result_7(base):
    return positive_power_result_14(base)
def power_if_positive_result_8(base):
    return positive_power_result_4(base)
def power_if_positive_result_9(base):
    return positive_power_result_15(base)
def power_if_positive_result_10(base):
    return positive_power_result_5(base)
def power_if_positive_result_11(base):
    return positive_power_result_16(base)
def power_if_positive_result_12(base):
    return positive_power_result_6(base)
def power_if_positive_result_13(base):
    return positive_power_result_17(base)
def power_if_positive_result_14(base):
    return positive_power_result_7(base)
def power_if_positive_result_15(base):
    return positive_power_result_18(base)
def power_if_positive_result_16(base):
    return positive_power_result_8(base)
def power_if_positive_result_17(base):
    return positive_power_result_19(base)
def power_if_positive_result_18(base):
    return positive_power_result_9(base)
def power_if_positive_result_19(base):
    return positive_power_result_20(base)
def power_if_positive_result_20(base):
    return positive_power_result_10(base)
def pow__3(base):
    return power_if_positive_result(base)
def pow__4(base):
    return power_if_positive_result_2(base)
def pow__5(base):
    return power_if_positive_result_3(base)
def pow__6(base):
    return power_if_positive_result_4(base)
def pow__7(base):
    return power_if_positive_result_5(base)
def pow__8(base):
    return power_if_positive_result_6(base)
def pow__9(base):
    return power_if_positive_result_7(base)
def pow__10(base):
    return power_if_positive_result_8(base)
def pow__11(base):
    return power_if_positive_result_9(base)
def pow__12(base):
    return power_if_positive_result_10(base)
def pow__13(base):
    return power_if_positive_result_11(base)
def pow__14(base):
    return power_if_positive_result_12(base)
def pow__15(base):
    return power_if_positive_result_13(base)
def pow__16(base):
    return power_if_positive_result_14(base)
def pow__17(base):
    return power_if_positive_result_15(base)
def pow__18(base):
    return power_if_positive_result_16(base)
def pow__19(base):
    return power_if_positive_result_17(base)
def pow__20(base):
    return power_if_positive_result_18(base)
def pow__21(base):
    return power_if_positive_result_19(base)
def pow__22(base):
    return power_if_positive_result_20(base)
def pow__23(base):
    return pow__22(base)
def pow__24(base):
    return pow__3(base)
def pow__25(base):
    return pow__4(base)
def pow__26(base):
    return pow__5(base)
def pow__27(base):
    return pow__6(base)
def pow__28(base):
    return pow__7(base)
def pow__29(base):
    return pow__8(base)
