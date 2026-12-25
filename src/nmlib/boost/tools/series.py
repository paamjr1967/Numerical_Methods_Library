"""series

(C) Copyright John Maddock 2005-2006.

Translated from boost/math/tools/series.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def sum_series(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_2(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_3(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_4(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_5(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_6(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_7(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_8(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_9(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_10(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_11(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_12(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_13(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_14(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_15(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_16(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_17(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_18(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_19(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_20(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_21(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_22(func, factor, max_terms, init_value):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
def sum_series_23(func, factor, max_terms):
    init_value = 0.0
    return sum_series(func, factor, max_terms, init_value)
def sum_series_24(func, factor, max_terms):
    init_value = 0.0
    return sum_series_2(func, factor, max_terms, init_value)
def sum_series_25(func, factor, max_terms):
    init_value = 0.0
    return sum_series_4(func, factor, max_terms, init_value)
def sum_series_26(func, factor, max_terms):
    init_value = 0.0
    return sum_series_6(func, factor, max_terms, init_value)
def sum_series_27(func, factor, max_terms):
    init_value = 0.0
    return sum_series_7(func, factor, max_terms, init_value)
def sum_series_28(func, factor, max_terms):
    init_value = 0.0
    return sum_series_8(func, factor, max_terms, init_value)
def sum_series_29(func, factor, max_terms):
    init_value = 0.0
    return sum_series_9(func, factor, max_terms, init_value)
def sum_series_30(func, factor, max_terms):
    init_value = 0.0
    return sum_series_10(func, factor, max_terms, init_value)
def sum_series_31(func, factor, max_terms):
    init_value = 0.0
    return sum_series_13(func, factor, max_terms, init_value)
def sum_series_32(func, factor, max_terms):
    init_value = 0.0
    return sum_series_14(func, factor, max_terms, init_value)
def sum_series_33(func, factor, max_terms):
    init_value = 0.0
    return sum_series_15(func, factor, max_terms, init_value)
def sum_series_34(func, factor, max_terms):
    init_value = 0.0
    return sum_series_16(func, factor, max_terms, init_value)
def sum_series_35(func, factor, max_terms):
    init_value = 0.0
    return sum_series_17(func, factor, max_terms, init_value)
def sum_series_36(func, factor, max_terms):
    init_value = 0.0
    return sum_series_18(func, factor, max_terms, init_value)
def sum_series_37(func, factor, max_terms):
    init_value = 0.0
    return sum_series_19(func, factor, max_terms, init_value)
def sum_series_38(func, factor, max_terms):
    init_value = 0.0
    return sum_series_20(func, factor, max_terms, init_value)
def sum_series_39(func, factor, max_terms):
    init_value = 0.0
    return sum_series_21(func, factor, max_terms, init_value)
def sum_series_40(func, factor, max_terms):
    init_value = 0.0
    return sum_series_22(func, factor, max_terms, init_value)
def checked_sum_series(func, factor, max_terms, init_value, norm):
    counter = max_terms[0][max_terms[1]]
    result = init_value
    next_term = 0.0
    while True:
        next_term = func()
        result += next_term
        norm[0][norm[1]] += abs(next_term)
        if not (abs(factor * result) < abs(next_term) and (counter := (counter - 1) & 0xffffffffffffffff) != 0): break
    max_terms[0][max_terms[1]] = (max_terms[0][max_terms[1]] - counter) & 0xffffffffffffffff
    return result
