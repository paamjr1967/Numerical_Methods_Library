"""roots

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/tools/roots.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _sign

function_84 = 'boost::math::tools::halley_iterate<%1%>'
def unpack_tuple(t, a, b):
    a[0][a[1]] = t[0]
    b[0][b[1]] = t[1]
def unpack_tuple_2(t, a, b, c):
    a[0][a[1]] = t[0]
    b[0][b[1]] = t[1]
    c[0][c[1]] = t[2]
def unpack_0(t, val):
    val[0][val[1]] = t[0]
def unpack_tuple_3(p, a, b):
    a[0][a[1]] = p[0]
    b[0][b[1]] = p[1]
def unpack_0_2(p, a):
    a[0][a[1]] = p[0]
def handle_zero_derivative(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0_2(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_2(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_3(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_4(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_5(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_6(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_7(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_8(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_9(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_10(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_11(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_12(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0_2(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_13(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_14(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_15(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def handle_zero_derivative_16(f, last_f0, f0, delta, result, guess, min_, max_):
    if last_f0[0][last_f0[1]] == 0.0:
        if result[0][result[1]] == min_:
            guess[0][guess[1]] = max_
        else:
            guess[0][guess[1]] = min_
        unpack_0(f(guess[0][guess[1]]), last_f0)
        delta[0][delta[1]] = guess[0][guess[1]] - result[0][result[1]]
    if _sign(last_f0[0][last_f0[1]]) * _sign(f0) < 0:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
    else:
        if delta[0][delta[1]] < 0.0:
            delta[0][delta[1]] = (result[0][result[1]] - max_)/2.0
        else:
            delta[0][delta[1]] = (result[0][result[1]] - min_)/2.0
def converged_onto_endpoint_without_root(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0_2(f[0][f[1]](b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_2(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_3(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_4(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f[0][f[1]](b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_5(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_6(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_7(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_8(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_9(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_10(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_11(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_12(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0_2(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_13(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_14(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_15(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def converged_onto_endpoint_without_root_16(f, result, delta, f0, first_f0, min_, max_):
    dmin = abs(result - min_)
    dmax = abs(max_ - result)
    b = min_ if dmin <= dmax else max_
    if (dmin if dmin <= dmax else dmax) > 2.0 * abs(delta):
        return False
    fb = [0.0]
    try:
        unpack_0(f(b), (fb, 0))
    except _overflow_error:
        return False
    return ((fb[0] != 0.0 and int(fb[0] < 0.0) == int(f0 < 0.0)) and abs(fb[0]) > abs(f0)/2.0) and abs(fb[0]) > abs(first_f0) * 1.4901161193847656e-08
def bisect(f, min_, max_, tol, max_iter):
    fmin = f(min_)
    fmax = f(max_)
    if fmin == 0.0:
        max_iter[0][max_iter[1]] = 2
        return [min_, min_]
    if fmax == 0.0:
        max_iter[0][max_iter[1]] = 2
        return [max_, max_]
    function = 'boost::math::tools::bisect<%1%>'
    if not (min_ < max_):
        return pair_from_single(_raise_evaluation_error(function, 'Arguments in wrong order in boost::math::tools::bisect (first arg=%1%)', min_))
    if fmin * fmax >= 0.0:
        return pair_from_single(_raise_evaluation_error(function, 'No change of sign in boost::math::tools::bisect, either there is no root to find, or there are multiple roots in the interval (f(min) = %1%).', fmin))
    count = max_iter[0][max_iter[1]]
    if count < 3:
        count = 0
    else:
        count = (count - 3) & 0xffffffffffffffff
    while count != 0 and 0 == int(tol(min_, max_)):
        mid = (min_ + max_)/2.0
        fmid = f(mid)
        if mid == max_ or mid == min_:
            break
        if fmid == 0.0:
            min_ = max_ = mid
            break
        elif _sign(fmid) * _sign(fmin) < 0:
            max_ = mid
        else:
            min_ = mid
            fmin = fmid
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [min_, max_]
def bisect_2(f, min_, max_, tol, max_iter):
    fmin = f(min_)
    fmax = f(max_)
    if fmin == 0.0:
        max_iter[0][max_iter[1]] = 2
        return [min_, min_]
    if fmax == 0.0:
        max_iter[0][max_iter[1]] = 2
        return [max_, max_]
    function = 'boost::math::tools::bisect<%1%>'
    if not (min_ < max_):
        return pair_from_single(_raise_evaluation_error(function, 'Arguments in wrong order in boost::math::tools::bisect (first arg=%1%)', min_))
    if fmin * fmax >= 0.0:
        return pair_from_single(_raise_evaluation_error(function, 'No change of sign in boost::math::tools::bisect, either there is no root to find, or there are multiple roots in the interval (f(min) = %1%).', fmin))
    count = max_iter[0][max_iter[1]]
    if count < 3:
        count = 0
    else:
        count = (count - 3) & 0xffffffffffffffff
    while count != 0 and 0 == int(tol(min_, max_)):
        mid = (min_ + max_)/2.0
        fmid = f(mid)
        if mid == max_ or mid == min_:
            break
        if fmid == 0.0:
            min_ = max_ = mid
            break
        elif _sign(fmid) * _sign(fmin) < 0:
            max_ = mid
        else:
            min_ = mid
            fmin = fmid
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [min_, max_]
def bisect_3(f, min_, max_, tol, max_iter):
    fmin = f(min_)
    fmax = f(max_)
    if fmin == 0.0:
        max_iter[0][max_iter[1]] = 2
        return [min_, min_]
    if fmax == 0.0:
        max_iter[0][max_iter[1]] = 2
        return [max_, max_]
    function = 'boost::math::tools::bisect<%1%>'
    if not (min_ < max_):
        return pair_from_single(_raise_evaluation_error(function, 'Arguments in wrong order in boost::math::tools::bisect (first arg=%1%)', min_))
    if fmin * fmax >= 0.0:
        return pair_from_single(_raise_evaluation_error(function, 'No change of sign in boost::math::tools::bisect, either there is no root to find, or there are multiple roots in the interval (f(min) = %1%).', fmin))
    count = max_iter[0][max_iter[1]]
    if count < 3:
        count = 0
    else:
        count = (count - 3) & 0xffffffffffffffff
    while count != 0 and 0 == int(tol(min_, max_)):
        mid = (min_ + max_)/2.0
        fmid = f(mid)
        if mid == max_ or mid == min_:
            break
        if fmid == 0.0:
            min_ = max_ = mid
            break
        elif _sign(fmid) * _sign(fmin) < 0:
            max_ = mid
        else:
            min_ = mid
            fmin = fmid
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return [min_, max_]
def bisect_4(f, min_, max_, tol, max_iter):
    return bisect(f, min_, max_, _cp(tol), max_iter)
def bisect_5(f, min_, max_, tol, max_iter):
    return bisect_2(_cp(f), min_, max_, tol, max_iter)
def bisect_6(f, min_, max_, tol, max_iter):
    return bisect_3(_cp(f), min_, max_, tol, max_iter)
def bisect_7(f, min_, max_, tol):
    m = [18446744073709551615]
    return bisect(f, min_, max_, _cp(tol), (m, 0))
def newton_raphson_iterate(f, guess, min_, max_, digits, max_iter):
    f = [f]
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple_3(f[0](result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative(f[0], (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root((f, 0), result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_2(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_2(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_2(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_3(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_3(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_3(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_4(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_5(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_5(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_5(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_6(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_6(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_6(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_7(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_7(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_7(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_8(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_8(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_8(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_9(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_9(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_9(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_10(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_10(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_10(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_11(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_11(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_11(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple_3(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_12(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_12(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_12(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_15(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_15(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_13(f, guess, min_, max_, digits, max_iter):
    guess = [guess]
    function = 'boost::math::tools::newton_raphson_iterate<%1%>'
    if not (min_ <= max_):
        return _raise_evaluation_error(function, 'Range arguments in wrong order in boost::math::tools::newton_raphson_iterate(first arg=%1%)', min_)
    if max_iter[0][max_iter[1]] == 0:
        return guess[0]
    f0 = [0.0]
    f1 = [0.0]
    last_f0 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [1.7976931348623157e+308]
    delta1 = 1.7976931348623157e+308
    delta2 = 1.7976931348623157e+308
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_
    max0 = max_
    first_f0 = 0.0
    sign_changed = False
    count = max_iter[0][max_iter[1]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        unpack_tuple(f(result[0]), (f0, 0), (f1, 0))
        count = (count - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_16(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_, max_)
        else:
            delta[0] = _div(f0[0], f1[0])
        if abs(delta[0] * 2.0) > abs(delta2):
            shift = (result[0] - min_)/2.0 if delta[0] > 0.0 else (result[0] - max_)/2.0
            if result[0] != 0.0 and abs(shift) > abs(result[0]):
                delta[0] = float(_sign(delta[0])) * abs(result[0])
            else:
                delta[0] = shift
            delta1 = 3.0 * delta[0]
            delta2 = 3.0 * delta[0]
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] <= min_:
            delta[0] = 0.5 * (guess[0] - min_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        elif result[0] >= max_:
            delta[0] = 0.5 * (guess[0] - max_)
            result[0] = guess[0] - delta[0]
            if result[0] == min_ or result[0] == max_:
                break
        if delta[0] > 0.0:
            max_ = guess[0]
            max_range_f = f0[0]
        else:
            min_ = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_16(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function, 'No root was found in boost::math::tools::newton_raphson_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    return result[0]
def newton_raphson_iterate_14(f, guess, min_, max_, digits):
    m = [18446744073709551615]
    return newton_raphson_iterate_12(_cp(f), guess, min_, max_, digits, (m, 0))
def halley_step_step(_a, f0, f1, f2):
    denom = 2.0 * f0
    num = 2.0 * f1 - f0 * _div(f2, f1)
    delta = 0.0
    if abs(num) < 1.0 and abs(denom) >= abs(num) * 1.7976931348623157e+308:
        delta = _div(f0, f1)
    else:
        delta = _div(denom, num)
    return delta
def bracket_root_towards_max(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(max_[0][max_[1]], guess), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess *= multiplier
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess = _div(guess, multiplier)
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        max_[0][max_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_min(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_max_2(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(max_[0][max_[1]], guess), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess *= multiplier
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess = _div(guess, multiplier)
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        max_[0][max_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_min_2(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_max_3(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(max_[0][max_[1]], guess), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess *= multiplier
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess = _div(guess, multiplier)
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        max_[0][max_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_min_3(f, guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_max_4(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(max_[0][max_[1]], guess), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess *= multiplier
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess = _div(guess, multiplier)
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        max_[0][max_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_min_4(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_max_5(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(max_[0][max_[1]], guess), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess *= multiplier
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            min_[0][min_[1]] = guess
            guess = _div(guess, multiplier)
            if guess > max_[0][max_[1]]:
                guess = max_[0][max_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        max_[0][max_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_min_5(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_min(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(guess, min_[0][min_[1]]), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess = _div(guess, multiplier)
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess *= multiplier
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        min_[0][min_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_max(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_min_2(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(guess, min_[0][min_[1]]), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess = _div(guess, multiplier)
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess *= multiplier
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        min_[0][min_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_max_2(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_min_3(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(guess, min_[0][min_[1]]), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess = _div(guess, multiplier)
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess *= multiplier
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        min_[0][min_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_max_3(f, guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_min_4(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(guess, min_[0][min_[1]]), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess = _div(guess, multiplier)
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess *= multiplier
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        min_[0][min_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_max_4(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def bracket_root_towards_min_5(f, guess, f0, min_, max_, count):
    if count[0][count[1]] < 2:
        return guess - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
    e = [0]
    _frexp(_div(guess, min_[0][min_[1]]), (e, 0))
    e[0] = abs(e[0])
    guess0 = guess
    multiplier = 2.0 if e[0] < 64 else _ldexp(1.0, _idiv(e[0], 32))
    f_current = [f0]
    if abs(min_[0][min_[1]]) < abs(max_[0][max_[1]]):
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess = _div(guess, multiplier)
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    else:
        while _preinc(count, -1) != 0 and int(f_current[0] < 0.0) == int(f0 < 0.0):
            max_[0][max_[1]] = guess
            guess *= multiplier
            if guess < min_[0][min_[1]]:
                guess = min_[0][min_[1]]
                f_current[0] = -f_current[0]
                break
            multiplier *= float(8 if e[0] > 1024 else 2)
            unpack_0(f(guess), (f_current, 0))
    if count[0][count[1]] != 0:
        min_[0][min_[1]] = guess
        if multiplier > 16.0:
            return guess0 - guess + bracket_root_towards_max_5(_cp(f), guess, f_current[0], min_, max_, count)
    return guess0 - (max_[0][max_[1]] + min_[0][min_[1]])/2.0
def second_order_root_finder(f, guess, min_, max_v, digits, max_iter):
    f = [f]
    guess = [guess]
    min_ = [min_]
    max_v = [max_v]
    if not (min_[0] < max_v[0]):
        return _raise_evaluation_error(function_84, 'Range arguments in wrong order in boost::math::tools::halley_iterate(first arg=%1%)', min_[0])
    f0 = [0.0]
    f1 = [0.0]
    f2 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [max(10000000.0 * guess[0], 10000000.0)]
    last_f0 = [0.0]
    delta1 = delta[0]
    delta2 = delta[0]
    out_of_bounds_sentry = False
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_[0]
    max0 = max_v[0]
    first_f0 = 0.0
    sign_changed = False
    count = [max_iter[0][max_iter[1]]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        try:
            unpack_tuple_2(f[0](result[0]), (f0, 0), (f1, 0), (f2, 0))
        except _overflow_error:
            f0[0] = 1.7976931348623157e+308 if max_v[0] > 0.0 else -2.2250738585072014e-308
            f1[0] = _wr((f2, 0), 0.0)
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_4(f[0], (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_[0], max_v[0])
        else:
            if f2[0] != 0.0:
                delta[0] = halley_step_step(result[0], f0[0], f1[0], f2[0])
                if _div(delta[0] * f1[0], f0[0]) < 0.0:
                    delta[0] = _div(f0[0], f1[0])
                    if abs(delta[0]) > 2.0 * abs(result[0]):
                        delta[0] = float((-1 if delta[0] < 0.0 else 1) * 2) * abs(result[0])
            else:
                delta[0] = _div(f0[0], f1[0])
        convergence = abs(_div(delta[0], delta2)) if abs(delta2) > 1.0 or abs(1.7976931348623157e+308 * delta2) > abs(delta[0]) else 1.7976931348623157e+308
        if convergence > 0.8 and convergence < 2.0:
            if abs(1000.0 * min_[0]) < abs(max_v[0]) if abs(min_[0]) < 1.0 else abs(_div(max_v[0], min_[0])) > 1000.0:
                if delta[0] > 0.0:
                    delta[0] = bracket_root_towards_min_3(f[0], result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                else:
                    delta[0] = bracket_root_towards_max_3(f[0], result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
            else:
                delta[0] = (result[0] - min_[0])/2.0 if delta[0] > 0.0 else (result[0] - max_v[0])/2.0
                if result[0] != 0.0 and abs(delta[0]) > result[0]:
                    delta[0] = float(_sign(delta[0])) * abs(result[0]) * 0.8999999761581421
            delta2 = delta[0] * 3.0
            delta1 = delta[0] * 3.0
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] < min_[0]:
            diff = 1000.0 if (abs(min_[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(min_[0]) else ((-1.7976931348623157e+308 if int(min_[0] < 0.0) != int(result[0] < 0.0) else 1.7976931348623157e+308) if abs(min_[0]) < 1.0 and abs(1.7976931348623157e+308 * min_[0]) < abs(result[0]) else _div(result[0], min_[0]))
            if abs(diff) < 1.0:
                diff = _div(1.0, diff)
            if (not out_of_bounds_sentry and diff > 0.0) and diff < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - min_[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_min_3(f[0], guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        elif result[0] > max_v[0]:
            diff2 = 1000.0 if (abs(max_v[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(max_v[0]) else _div(result[0], max_v[0])
            if abs(diff2) < 1.0:
                diff2 = _div(1.0, diff2)
            if (not out_of_bounds_sentry and diff2 > 0.0) and diff2 < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - max_v[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_max_3(f[0], guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        if delta[0] > 0.0:
            max_v[0] = guess[0]
            max_range_f = f0[0]
        else:
            min_[0] = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function_84, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_4((f, 0), result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function_84, 'No root was found in boost::math::tools::halley_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    return result[0]
def second_order_root_finder_2(f, guess, min_, max_v, digits, max_iter):
    f = [f]
    guess = [guess]
    min_ = [min_]
    max_v = [max_v]
    if not (min_[0] < max_v[0]):
        return _raise_evaluation_error(function_84, 'Range arguments in wrong order in boost::math::tools::halley_iterate(first arg=%1%)', min_[0])
    f0 = [0.0]
    f1 = [0.0]
    f2 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [max(10000000.0 * guess[0], 10000000.0)]
    last_f0 = [0.0]
    delta1 = delta[0]
    delta2 = delta[0]
    out_of_bounds_sentry = False
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_[0]
    max0 = max_v[0]
    first_f0 = 0.0
    sign_changed = False
    count = [max_iter[0][max_iter[1]]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        try:
            unpack_tuple_2(f[0](result[0]), (f0, 0), (f1, 0), (f2, 0))
        except _overflow_error:
            f0[0] = 1.7976931348623157e+308 if max_v[0] > 0.0 else -2.2250738585072014e-308
            f1[0] = _wr((f2, 0), 0.0)
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_4(f[0], (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_[0], max_v[0])
        else:
            if f2[0] != 0.0:
                delta[0] = schroder_stepper_step(result[0], f0[0], f1[0], f2[0])
                if _div(delta[0] * f1[0], f0[0]) < 0.0:
                    delta[0] = _div(f0[0], f1[0])
                    if abs(delta[0]) > 2.0 * abs(result[0]):
                        delta[0] = float((-1 if delta[0] < 0.0 else 1) * 2) * abs(result[0])
            else:
                delta[0] = _div(f0[0], f1[0])
        convergence = abs(_div(delta[0], delta2)) if abs(delta2) > 1.0 or abs(1.7976931348623157e+308 * delta2) > abs(delta[0]) else 1.7976931348623157e+308
        if convergence > 0.8 and convergence < 2.0:
            if abs(1000.0 * min_[0]) < abs(max_v[0]) if abs(min_[0]) < 1.0 else abs(_div(max_v[0], min_[0])) > 1000.0:
                if delta[0] > 0.0:
                    delta[0] = bracket_root_towards_min_3(f[0], result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                else:
                    delta[0] = bracket_root_towards_max_3(f[0], result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
            else:
                delta[0] = (result[0] - min_[0])/2.0 if delta[0] > 0.0 else (result[0] - max_v[0])/2.0
                if result[0] != 0.0 and abs(delta[0]) > result[0]:
                    delta[0] = float(_sign(delta[0])) * abs(result[0]) * 0.8999999761581421
            delta2 = delta[0] * 3.0
            delta1 = delta[0] * 3.0
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] < min_[0]:
            diff = 1000.0 if (abs(min_[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(min_[0]) else ((-1.7976931348623157e+308 if int(min_[0] < 0.0) != int(result[0] < 0.0) else 1.7976931348623157e+308) if abs(min_[0]) < 1.0 and abs(1.7976931348623157e+308 * min_[0]) < abs(result[0]) else _div(result[0], min_[0]))
            if abs(diff) < 1.0:
                diff = _div(1.0, diff)
            if (not out_of_bounds_sentry and diff > 0.0) and diff < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - min_[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_min_3(f[0], guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        elif result[0] > max_v[0]:
            diff2 = 1000.0 if (abs(max_v[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(max_v[0]) else _div(result[0], max_v[0])
            if abs(diff2) < 1.0:
                diff2 = _div(1.0, diff2)
            if (not out_of_bounds_sentry and diff2 > 0.0) and diff2 < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - max_v[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_max_3(f[0], guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        if delta[0] > 0.0:
            max_v[0] = guess[0]
            max_range_f = f0[0]
        else:
            min_[0] = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function_84, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_4((f, 0), result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function_84, 'No root was found in boost::math::tools::halley_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    return result[0]
def second_order_root_finder_3(f, guess, min_, max_v, digits, max_iter):
    guess = [guess]
    min_ = [min_]
    max_v = [max_v]
    if not (min_[0] < max_v[0]):
        return _raise_evaluation_error(function_84, 'Range arguments in wrong order in boost::math::tools::halley_iterate(first arg=%1%)', min_[0])
    f0 = [0.0]
    f1 = [0.0]
    f2 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [max(10000000.0 * guess[0], 10000000.0)]
    last_f0 = [0.0]
    delta1 = delta[0]
    delta2 = delta[0]
    out_of_bounds_sentry = False
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_[0]
    max0 = max_v[0]
    first_f0 = 0.0
    sign_changed = False
    count = [max_iter[0][max_iter[1]]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        try:
            unpack_tuple_2(f(result[0]), (f0, 0), (f1, 0), (f2, 0))
        except _overflow_error:
            f0[0] = 1.7976931348623157e+308 if max_v[0] > 0.0 else -2.2250738585072014e-308
            f1[0] = _wr((f2, 0), 0.0)
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_13(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_[0], max_v[0])
        else:
            if f2[0] != 0.0:
                delta[0] = halley_step_step(result[0], f0[0], f1[0], f2[0])
                if _div(delta[0] * f1[0], f0[0]) < 0.0:
                    delta[0] = _div(f0[0], f1[0])
                    if abs(delta[0]) > 2.0 * abs(result[0]):
                        delta[0] = float((-1 if delta[0] < 0.0 else 1) * 2) * abs(result[0])
            else:
                delta[0] = _div(f0[0], f1[0])
        convergence = abs(_div(delta[0], delta2)) if abs(delta2) > 1.0 or abs(1.7976931348623157e+308 * delta2) > abs(delta[0]) else 1.7976931348623157e+308
        if convergence > 0.8 and convergence < 2.0:
            if abs(1000.0 * min_[0]) < abs(max_v[0]) if abs(min_[0]) < 1.0 else abs(_div(max_v[0], min_[0])) > 1000.0:
                if delta[0] > 0.0:
                    delta[0] = bracket_root_towards_min_4(_cp(f), result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                else:
                    delta[0] = bracket_root_towards_max_4(_cp(f), result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
            else:
                delta[0] = (result[0] - min_[0])/2.0 if delta[0] > 0.0 else (result[0] - max_v[0])/2.0
                if result[0] != 0.0 and abs(delta[0]) > result[0]:
                    delta[0] = float(_sign(delta[0])) * abs(result[0]) * 0.8999999761581421
            delta2 = delta[0] * 3.0
            delta1 = delta[0] * 3.0
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] < min_[0]:
            diff = 1000.0 if (abs(min_[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(min_[0]) else ((-1.7976931348623157e+308 if int(min_[0] < 0.0) != int(result[0] < 0.0) else 1.7976931348623157e+308) if abs(min_[0]) < 1.0 and abs(1.7976931348623157e+308 * min_[0]) < abs(result[0]) else _div(result[0], min_[0]))
            if abs(diff) < 1.0:
                diff = _div(1.0, diff)
            if (not out_of_bounds_sentry and diff > 0.0) and diff < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - min_[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_min_4(_cp(f), guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        elif result[0] > max_v[0]:
            diff2 = 1000.0 if (abs(max_v[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(max_v[0]) else _div(result[0], max_v[0])
            if abs(diff2) < 1.0:
                diff2 = _div(1.0, diff2)
            if (not out_of_bounds_sentry and diff2 > 0.0) and diff2 < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - max_v[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_max_4(_cp(f), guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        if delta[0] > 0.0:
            max_v[0] = guess[0]
            max_range_f = f0[0]
        else:
            min_[0] = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function_84, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_13(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function_84, 'No root was found in boost::math::tools::halley_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    return result[0]
def second_order_root_finder_4(f, guess, min_, max_v, digits, max_iter):
    guess = [guess]
    min_ = [min_]
    max_v = [max_v]
    if not (min_[0] < max_v[0]):
        return _raise_evaluation_error(function_84, 'Range arguments in wrong order in boost::math::tools::halley_iterate(first arg=%1%)', min_[0])
    f0 = [0.0]
    f1 = [0.0]
    f2 = [0.0]
    result = [guess[0]]
    factor = _ldexp(1.0, 1 - digits)
    delta = [max(10000000.0 * guess[0], 10000000.0)]
    last_f0 = [0.0]
    delta1 = delta[0]
    delta2 = delta[0]
    out_of_bounds_sentry = False
    max_range_f = 0.0
    min_range_f = 0.0
    min0 = min_[0]
    max0 = max_v[0]
    first_f0 = 0.0
    sign_changed = False
    count = [max_iter[0][max_iter[1]]]
    while True:
        last_f0[0] = f0[0]
        delta2 = delta1
        delta1 = delta[0]
        try:
            unpack_tuple_2(f(result[0]), (f0, 0), (f1, 0), (f2, 0))
        except _overflow_error:
            f0[0] = 1.7976931348623157e+308 if max_v[0] > 0.0 else -2.2250738585072014e-308
            f1[0] = _wr((f2, 0), 0.0)
        count[0] = (count[0] - 1) & 0xffffffffffffffff
        if 0.0 == f0[0]:
            break
        if first_f0 == 0.0:
            first_f0 = f0[0]
        elif int(f0[0] < 0.0) != int(first_f0 < 0.0):
            sign_changed = True
        if f1[0] == 0.0:
            handle_zero_derivative_14(_cp(f), (last_f0, 0), f0[0], (delta, 0), (result, 0), (guess, 0), min_[0], max_v[0])
        else:
            if f2[0] != 0.0:
                delta[0] = halley_step_step(result[0], f0[0], f1[0], f2[0])
                if _div(delta[0] * f1[0], f0[0]) < 0.0:
                    delta[0] = _div(f0[0], f1[0])
                    if abs(delta[0]) > 2.0 * abs(result[0]):
                        delta[0] = float((-1 if delta[0] < 0.0 else 1) * 2) * abs(result[0])
            else:
                delta[0] = _div(f0[0], f1[0])
        convergence = abs(_div(delta[0], delta2)) if abs(delta2) > 1.0 or abs(1.7976931348623157e+308 * delta2) > abs(delta[0]) else 1.7976931348623157e+308
        if convergence > 0.8 and convergence < 2.0:
            if abs(1000.0 * min_[0]) < abs(max_v[0]) if abs(min_[0]) < 1.0 else abs(_div(max_v[0], min_[0])) > 1000.0:
                if delta[0] > 0.0:
                    delta[0] = bracket_root_towards_min_5(_cp(f), result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                else:
                    delta[0] = bracket_root_towards_max_5(_cp(f), result[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
            else:
                delta[0] = (result[0] - min_[0])/2.0 if delta[0] > 0.0 else (result[0] - max_v[0])/2.0
                if result[0] != 0.0 and abs(delta[0]) > result[0]:
                    delta[0] = float(_sign(delta[0])) * abs(result[0]) * 0.8999999761581421
            delta2 = delta[0] * 3.0
            delta1 = delta[0] * 3.0
        guess[0] = result[0]
        result[0] -= delta[0]
        if result[0] < min_[0]:
            diff = 1000.0 if (abs(min_[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(min_[0]) else ((-1.7976931348623157e+308 if int(min_[0] < 0.0) != int(result[0] < 0.0) else 1.7976931348623157e+308) if abs(min_[0]) < 1.0 and abs(1.7976931348623157e+308 * min_[0]) < abs(result[0]) else _div(result[0], min_[0]))
            if abs(diff) < 1.0:
                diff = _div(1.0, diff)
            if (not out_of_bounds_sentry and diff > 0.0) and diff < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - min_[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_min_5(_cp(f), guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        elif result[0] > max_v[0]:
            diff2 = 1000.0 if (abs(max_v[0]) < 1.0 and abs(result[0]) > 1.0) and _div(1.7976931348623157e+308, abs(result[0])) < abs(max_v[0]) else _div(result[0], max_v[0])
            if abs(diff2) < 1.0:
                diff2 = _div(1.0, diff2)
            if (not out_of_bounds_sentry and diff2 > 0.0) and diff2 < 3.0:
                delta[0] = 0.9900000095367432 * (guess[0] - max_v[0])
                result[0] = guess[0] - delta[0]
                out_of_bounds_sentry = True
            else:
                if abs(float_distance_2(min_[0], max_v[0])) < 2.0:
                    result[0] = _wr((guess, 0), (min_[0] + max_v[0])/2.0)
                    break
                delta[0] = bracket_root_towards_max_5(_cp(f), guess[0], f0[0], (min_, 0), (max_v, 0), (count, 0))
                result[0] = guess[0] - delta[0]
                if result[0] >= max_v[0]:
                    result[0] = float_prior_2(max_v[0])
                if result[0] <= min_[0]:
                    result[0] = float_next_2(min_[0])
                guess[0] = min_[0]
                if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
                continue
        if delta[0] > 0.0:
            max_v[0] = guess[0]
            max_range_f = f0[0]
        else:
            min_[0] = guess[0]
            min_range_f = f0[0]
        if max_range_f * min_range_f > 0.0:
            return _raise_evaluation_error(function_84, 'There appears to be no root to be found in boost::math::tools::newton_raphson_iterate, perhaps we have a local minima near current best guess of %1%', guess[0])
        if not (count[0] != 0 and abs(result[0] * factor) < abs(delta[0])): break
    if (f0[0] != 0.0 and not sign_changed) and converged_onto_endpoint_without_root_14(f, result[0], delta[0], f0[0], first_f0, min0, max0):
        return _raise_evaluation_error(function_84, 'No root was found in boost::math::tools::halley_iterate: the iteration converged onto an end of the search range without f changing sign, try a different initial guess or range. Current best guess is %1%', result[0])
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    return result[0]
def halley_iterate(f, guess, min_, max_, digits, max_iter):
    return second_order_root_finder(f, guess, min_, max_, digits, max_iter)
def halley_iterate_2(f, guess, min_, max_, digits, max_iter):
    return second_order_root_finder_3(_cp(f), guess, min_, max_, digits, max_iter)
def halley_iterate_3(f, guess, min_, max_, digits, max_iter):
    return second_order_root_finder_4(_cp(f), guess, min_, max_, digits, max_iter)
def schroder_stepper_step(x, f0, f1, f2):
    ratio = _div(f0, f1)
    delta = 0.0
    if x != 0.0 and abs(_div(ratio, x)) < 0.1:
        delta = ratio + _div(f2, 2.0 * f1) * ratio * ratio
        if delta * ratio < 0.0:
            delta = ratio
    else:
        delta = ratio
    return delta
def schroder_iterate(f, guess, min_, max_, digits, max_iter):
    return second_order_root_finder_2(f, guess, min_, max_, digits, max_iter)
def complex_newton(g, guess, max_iterations):
    z0 = guess + complex(1.0)
    z1 = guess + complex(0.0, 1.0)
    z2 = guess
    while True:
        pair = g(z2)
        if _cnorm(pair[1]) == 0.0:
            q = _cdiv(z2 - z1, z1 - z0)
            P0 = g(z0)
            P1 = g(z1)
            qp1 = complex(1.0) + q
            A = q * (pair[0] - qp1 * P1[0] + q * P0[0])
            B = (complex(2.0) * q + complex(1.0)) * pair[0] - qp1 * qp1 * P1[0] + q * q * P0[0]
            C = qp1 * pair[0]
            rad = _csqrt(B * B - complex(4.0) * A * C)
            denom1 = B + rad
            denom2 = B - rad
            correction = (z1 - z2) * complex(2.0) * C
            if _cnorm(denom1) > _cnorm(denom2):
                correction = _cdiv(correction, denom1)
            else:
                correction = _cdiv(correction, denom2)
            z0 = z1
            z1 = z2
            z2 = z2 + correction
        else:
            z0 = z1
            z1 = z2
            z2 = z2 - _cdiv(pair[0], pair[1])
        tol = max(abs(z2) * 2.220446049250313e-16, 2.220446049250313e-16)
        real_close = (abs(z0.real - z1.real) < tol and abs(z0.real - z2.real) < tol) and abs(z1.real - z2.real) < tol
        imag_close = (abs(z0.imag - z1.imag) < tol and abs(z0.imag - z2.imag) < tol) and abs(z1.imag - z2.imag) < tol
        if real_close and imag_close:
            return z2
        if not (max_iterations, max_iterations := max_iterations - 1)[0] != 0: break
    pair2 = g(z2)
    if abs(pair2[0]) < _sqrt(2.220446049250313e-16):
        return z2
    return complex(_nan, _nan)
def discriminant(a, b, c):
    w = 4.0 * a * c
    e = _fma(-c, 4.0 * a, w)
    f = _fma(b, b, -w)
    return f + e
def quadratic_roots_imp(a, b, c):
    nan_ = _nan
    if a == 0.0:
        if b == 0.0 and c != 0.0:
            return [nan_, nan_]
        elif b == 0.0 and c == 0.0:
            return [0.0, 0.0]
        return [_div(-c, b), _div(-c, b)]
    if b == 0.0:
        x0_sq = _div(-c, a)
        if x0_sq < 0.0:
            return [nan_, nan_]
        x0 = _sqrt(x0_sq)
        return [-x0, x0]
    discriminant_v = discriminant(a, b, c)
    if discriminant_v < 0.0:
        return [nan_, nan_]
    q = (-(b + _copysign(_sqrt(discriminant_v), b)))/2.0
    x0_2 = _div(q, a)
    x1 = _div(c, q)
    if x0_2 < x1:
        return [x0_2, x1]
    return [x1, x0_2]
def quadratic_roots(a, b, c):
    return quadratic_roots_imp(a, b, c)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import pair_from_single
from ..special_functions.next import float_distance_2, float_next_2, float_prior_2
