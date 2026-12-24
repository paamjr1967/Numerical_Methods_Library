"""Translated from interpolation/steffen.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Jean-François Caron
Author:  J.-F. Caron
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _ps
from .._types import gsl_interp_type

class steffen_state_t(_Struct):
    __slots__ = ('a', 'b', 'c', 'd', 'y_prime')

    def __init__(self, a=None, b=None, c=None, d=None, y_prime=None):
        self.a = a
        self.b = b
        self.c = c
        self.d = d
        self.y_prime = y_prime

    def copy(self):
        return steffen_state_t(self.a, self.b, self.c, self.d, self.y_prime)

def integ_eval(ai, bi, ci, di, xi, a, b):
    r1 = a - xi
    r2 = b - xi
    r12 = r1 + r2
    bterm = 0.5 * bi * r12
    cterm = 0.3333333333333333 * ci * (r1 * r1 + r2 * r2 + r1 * r2)
    dterm = 0.25 * di * r12 * (r1 * r1 + r2 * r2)
    return (b - a) * (ai + bterm + cterm + dterm)

def steffen_alloc(size):
    state = steffen_state_t()
    if state is None:
        gsl_error('failed to allocate space for state', 8)
        return None
    state.a = ([0.0] * size, 0)
    if state.a is None:
        steffen_free(state)
        gsl_error('failed to allocate space for a', 8)
        return None
    state.b = ([0.0] * size, 0)
    if state.b is None:
        steffen_free(state)
        gsl_error('failed to allocate space for b', 8)
        return None
    state.c = ([0.0] * size, 0)
    if state.c is None:
        steffen_free(state)
        gsl_error('failed to allocate space for c', 8)
        return None
    state.d = ([0.0] * size, 0)
    if state.d is None:
        steffen_free(state)
        gsl_error('failed to allocate space for d', 8)
        return None
    state.y_prime = ([0.0] * size, 0)
    if state.y_prime is None:
        steffen_free(state)
        gsl_error('failed to allocate space for y_prime', 8)
        return None
    return state

def steffen_init(vstate, x_array, y_array, size):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, steffen_state_t)
    a = state.a
    a_b, a_o = a or _N
    b = state.b
    b_b, b_o = b or _N
    c = state.c
    c_b, c_o = c or _N
    d = state.d
    d_b, d_o = d or _N
    y_prime = state.y_prime
    y_prime_b, y_prime_o = y_prime or _N
    h0 = x_array_b[x_array_o + 1] - x_array_b[x_array_o]
    s0 = (y_array_b[y_array_o + 1] - y_array_b[y_array_o]) / h0 if h0 else _fdiv(y_array_b[y_array_o + 1] - y_array_b[y_array_o], h0)
    y_prime_b[y_prime_o] = s0
    for i in range(1, size - 1 & 18446744073709551615):
        hi = x_array_b[x_array_o + (i + 1)] - x_array_b[x_array_o + i]
        him1 = x_array_b[x_array_o + i] - x_array_b[x_array_o + (i - 1)]
        si = (y_array_b[y_array_o + (i + 1)] - y_array_b[y_array_o + i]) / hi if hi else _fdiv(y_array_b[y_array_o + (i + 1)] - y_array_b[y_array_o + i], hi)
        sim1 = (y_array_b[y_array_o + i] - y_array_b[y_array_o + (i - 1)]) / him1 if him1 else _fdiv(y_array_b[y_array_o + i] - y_array_b[y_array_o + (i - 1)], him1)
        pi = _fdiv(sim1 * hi + si * him1, him1 + hi)
        y_prime_b[y_prime_o + i] = (steffen_copysign(1.0, sim1) + steffen_copysign(1.0, si)) * (abs(sim1) if abs(sim1) < (abs(si) if abs(si) < 0.5 * abs(pi) else 0.5 * abs(pi)) else abs(si) if abs(si) < 0.5 * abs(pi) else 0.5 * abs(pi))
    y_prime_b[y_prime_o + (size - 1)] = _fdiv(y_array_b[y_array_o + (size - 1)] - y_array_b[y_array_o + (size - 2)], x_array_b[x_array_o + (size - 1)] - x_array_b[x_array_o + (size - 2)])
    for i in range(size - 1 & 18446744073709551615):
        hi = x_array_b[x_array_o + (i + 1)] - x_array_b[x_array_o + i]
        si = (y_array_b[y_array_o + (i + 1)] - y_array_b[y_array_o + i]) / hi if hi else _fdiv(y_array_b[y_array_o + (i + 1)] - y_array_b[y_array_o + i], hi)
        a_b[a_o + i] = ((y_prime_b[y_prime_o + i] + y_prime_b[y_prime_o + (i + 1)] - 2.0 * si) / hi if hi else _fdiv(y_prime_b[y_prime_o + i] + y_prime_b[y_prime_o + (i + 1)] - 2.0 * si, hi)) / hi if hi else _fdiv((y_prime_b[y_prime_o + i] + y_prime_b[y_prime_o + (i + 1)] - 2.0 * si) / hi if hi else _fdiv(y_prime_b[y_prime_o + i] + y_prime_b[y_prime_o + (i + 1)] - 2.0 * si, hi), hi)
        b_b[b_o + i] = (3.0 * si - 2.0 * y_prime_b[y_prime_o + i] - y_prime_b[y_prime_o + (i + 1)]) / hi if hi else _fdiv(3.0 * si - 2.0 * y_prime_b[y_prime_o + i] - y_prime_b[y_prime_o + (i + 1)], hi)
        c_b[c_o + i] = y_prime_b[y_prime_o + i]
        d_b[d_o + i] = y_array_b[y_array_o + i]
    return 0

def steffen_free(vstate):
    state = _ps(vstate, steffen_state_t)
    if not state is not None:
        return

def steffen_eval(vstate, x_array, y_array, size, x, a, y):
    state = _ps(vstate, steffen_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array[0][x_array[1] + index]
    delx = x - x_lo
    a_1 = state.a[0][state.a[1] + index]
    b = state.b[0][state.b[1] + index]
    c = state.c[0][state.c[1] + index]
    d = state.d[0][state.d[1] + index]
    y[0][y[1]] = d + delx * (c + delx * (b + delx * a_1))
    return 0

def steffen_eval_deriv(vstate, x_array, y_array, size, x, a, dydx):
    state = _ps(vstate, steffen_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array[0][x_array[1] + index]
    delx = x - x_lo
    a_1 = state.a[0][state.a[1] + index]
    b = state.b[0][state.b[1] + index]
    c = state.c[0][state.c[1] + index]
    dydx[0][dydx[1]] = c + delx * (2.0 * b + delx * 3.0 * a_1)
    return 0

def steffen_eval_deriv2(vstate, x_array, y_array, size, x, a, y_pp):
    state = _ps(vstate, steffen_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array[0][x_array[1] + index]
    delx = x - x_lo
    a_1 = state.a[0][state.a[1] + index]
    b = state.b[0][state.b[1] + index]
    y_pp[0][y_pp[1]] = 6.0 * a_1 * delx + 2.0 * b
    return 0

def steffen_eval_integ(vstate, x_array, y_array, size, acc, a, b, result):
    x_array_b, x_array_o = x_array or _N
    state = _ps(vstate, steffen_state_t)
    if acc is not None:
        index_a = gsl_interp_accel_find(acc, x_array, size, a)
        index_b = gsl_interp_accel_find(acc, x_array, size, b)
    else:
        index_a = gsl_interp_bsearch(x_array, a, 0, size - 1 & 18446744073709551615)
        index_b = gsl_interp_bsearch(x_array, b, 0, size - 1 & 18446744073709551615)
    result[0][result[1]] = 0.0
    for i in range(index_a, index_b + 1):
        x_hi = x_array_b[x_array_o + (i + 1)]
        x_lo = x_array_b[x_array_o + i]
        dx = x_hi - x_lo
        if dx != 0.0:
            x1 = a - x_lo if i == index_a else 0.0
            x2 = b - x_lo if i == index_b else x_hi - x_lo
            result[0][result[1]] += 0.25 * state.a[0][state.a[1] + i] * (x2 * x2 * x2 * x2 - x1 * x1 * x1 * x1) + 0.3333333333333333 * state.b[0][state.b[1] + i] * (x2 * x2 * x2 - x1 * x1 * x1) + 0.5 * state.c[0][state.c[1] + i] * (x2 * x2 - x1 * x1) + state.d[0][state.d[1] + i] * (x2 - x1)
        else:
            result[0][result[1]] = 0.0
            return 4
    return 0

def steffen_copysign(x, y):
    if x < 0.0 and y > 0.0 or (x > 0.0 and y < 0.0):
        return -x
    return x
steffen_type = gsl_interp_type('steffen', 3, steffen_alloc, steffen_init, steffen_eval, steffen_eval_deriv, steffen_eval_deriv2, steffen_eval_integ, steffen_free)
gsl_interp_steffen = steffen_type
from .._err import gsl_error
from ..interpolation.inline import gsl_interp_accel_find, gsl_interp_bsearch
