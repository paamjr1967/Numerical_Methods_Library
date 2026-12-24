"""Translated from interpolation/akima.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _ps
from .._types import gsl_interp_type

class akima_state_t(_Struct):
    __slots__ = ('b', 'c', 'd', '_m')

    def __init__(self, b=None, c=None, d=None, _m=None):
        self.b = b
        self.c = c
        self.d = d
        self._m = _m

    def copy(self):
        return akima_state_t(self.b, self.c, self.d, self._m)

def integ_eval(ai, bi, ci, di, xi, a, b):
    r1 = a - xi
    r2 = b - xi
    r12 = r1 + r2
    bterm = 0.5 * bi * r12
    cterm = 0.3333333333333333 * ci * (r1 * r1 + r2 * r2 + r1 * r2)
    dterm = 0.25 * di * r12 * (r1 * r1 + r2 * r2)
    return (b - a) * (ai + bterm + cterm + dterm)

def akima_alloc(size):
    state = akima_state_t()
    if state is None:
        gsl_error('failed to allocate space for state', 8)
        return None
    state.b = ([0.0] * size, 0)
    if state.b is None:
        gsl_error('failed to allocate space for b', 8)
        return None
    state.c = ([0.0] * size, 0)
    if state.c is None:
        gsl_error('failed to allocate space for c', 8)
        return None
    state.d = ([0.0] * size, 0)
    if state.d is None:
        gsl_error('failed to allocate space for d', 8)
        return None
    state._m = ([0.0] * (size + 4), 0)
    if state._m is None:
        gsl_error('failed to allocate space for _m', 8)
        return None
    return state

def akima_calc(x_array, b, c, d, size, m):
    x_array_b, x_array_o = x_array or _N
    b_b, b_o = b or _N
    c_b, c_o = c or _N
    d_b, d_o = d or _N
    m_b, m_o = m or _N
    for i in range(size - 1 & 18446744073709551615):
        NE = abs(m_b[m_o + (i + 1)] - m_b[m_o + i]) + abs(m_b[m_o + (i - 1)] - m_b[m_o + (i - 2)])
        if NE == 0.0:
            b_b[b_o + i] = m_b[m_o + i]
            c_b[c_o + i] = 0.0
            d_b[d_o + i] = 0.0
        else:
            h_i = x_array_b[x_array_o + (i + 1)] - x_array_b[x_array_o + i]
            NE_next = abs(m_b[m_o + (i + 2)] - m_b[m_o + (i + 1)]) + abs(m_b[m_o + i] - m_b[m_o + (i - 1)])
            alpha_i = abs(m_b[m_o + (i - 1)] - m_b[m_o + (i - 2)]) / NE if NE else _fdiv(abs(m_b[m_o + (i - 1)] - m_b[m_o + (i - 2)]), NE)
            if NE_next == 0.0:
                tL_ip1 = m_b[m_o + (i + 1)]
            else:
                alpha_ip1 = abs(m_b[m_o + i] - m_b[m_o + (i - 1)]) / NE_next if NE_next else _fdiv(abs(m_b[m_o + i] - m_b[m_o + (i - 1)]), NE_next)
                tL_ip1 = (1.0 - alpha_ip1) * m_b[m_o + i] + alpha_ip1 * m_b[m_o + (i + 1)]
            b_b[b_o + i] = (1.0 - alpha_i) * m_b[m_o + (i - 1)] + alpha_i * m_b[m_o + i]
            c_b[c_o + i] = (3.0 * m_b[m_o + i] - 2.0 * b_b[b_o + i] - tL_ip1) / h_i if h_i else _fdiv(3.0 * m_b[m_o + i] - 2.0 * b_b[b_o + i] - tL_ip1, h_i)
            d_b[d_o + i] = _fdiv(b_b[b_o + i] + tL_ip1 - 2.0 * m_b[m_o + i], h_i * h_i)

def akima_init(vstate, x_array, y_array, size):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, akima_state_t)
    m = (state._m[0], state._m[1] + 2)
    m_b, m_o = m or _N
    for i in range((size - 2 & 18446744073709551615) + 1):
        m_b[m_o + i] = _fdiv(y_array_b[y_array_o + (i + 1)] - y_array_b[y_array_o + i], x_array_b[x_array_o + (i + 1)] - x_array_b[x_array_o + i])
    m_b[m_o + -2] = 3.0 * m_b[m_o] - 2.0 * m_b[m_o + 1]
    m_b[m_o + -1] = 2.0 * m_b[m_o] - m_b[m_o + 1]
    m_b[m_o + (size - 1)] = 2.0 * m_b[m_o + (size - 2)] - m_b[m_o + (size - 3)]
    m_b[m_o + size] = 3.0 * m_b[m_o + (size - 2)] - 2.0 * m_b[m_o + (size - 3)]
    akima_calc(x_array, state.b, state.c, state.d, size, m)
    return 0

def akima_init_periodic(vstate, x_array, y_array, size):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, akima_state_t)
    m = (state._m[0], state._m[1] + 2)
    m_b, m_o = m or _N
    for i in range((size - 2 & 18446744073709551615) + 1):
        m_b[m_o + i] = _fdiv(y_array_b[y_array_o + (i + 1)] - y_array_b[y_array_o + i], x_array_b[x_array_o + (i + 1)] - x_array_b[x_array_o + i])
    m_b[m_o + -2] = m_b[m_o + (size - 1 - 2)]
    m_b[m_o + -1] = m_b[m_o + (size - 1 - 1)]
    m_b[m_o + (size - 1)] = m_b[m_o]
    m_b[m_o + size] = m_b[m_o + 1]
    akima_calc(x_array, state.b, state.c, state.d, size, m)
    return 0

def akima_free(vstate):
    state = _ps(vstate, akima_state_t)

def akima_eval(vstate, x_array, y_array, size, x, a, y):
    state = _ps(vstate, akima_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array[0][x_array[1] + index]
    delx = x - x_lo
    b = state.b[0][state.b[1] + index]
    c = state.c[0][state.c[1] + index]
    d = state.d[0][state.d[1] + index]
    y[0][y[1]] = y_array[0][y_array[1] + index] + delx * (b + delx * (c + d * delx))
    return 0

def akima_eval_deriv(vstate, x_array, y_array, size, x, a, dydx):
    state = _ps(vstate, akima_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array[0][x_array[1] + index]
    delx = x - x_lo
    b = state.b[0][state.b[1] + index]
    c = state.c[0][state.c[1] + index]
    d = state.d[0][state.d[1] + index]
    dydx[0][dydx[1]] = b + delx * (2.0 * c + 3.0 * d * delx)
    return 0

def akima_eval_deriv2(vstate, x_array, y_array, size, x, a, y_pp):
    state = _ps(vstate, akima_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_lo = x_array[0][x_array[1] + index]
    delx = x - x_lo
    c = state.c[0][state.c[1] + index]
    d = state.d[0][state.d[1] + index]
    y_pp[0][y_pp[1]] = 2.0 * c + 6.0 * d * delx
    return 0

def akima_eval_integ(vstate, x_array, y_array, size, acc, a, b, result):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, akima_state_t)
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
        y_lo = y_array_b[y_array_o + i]
        dx = x_hi - x_lo
        if dx != 0.0:
            if i == index_a or i == index_b:
                x1 = a if i == index_a else x_lo
                x2 = b if i == index_b else x_hi
                result[0][result[1]] += integ_eval(y_lo, state.b[0][state.b[1] + i], state.c[0][state.c[1] + i], state.d[0][state.d[1] + i], x_lo, x1, x2)
            else:
                result[0][result[1]] += dx * (y_lo + dx * (0.5 * state.b[0][state.b[1] + i] + dx * (state.c[0][state.c[1] + i] / 3.0 + 0.25 * state.d[0][state.d[1] + i] * dx)))
        else:
            result[0][result[1]] = 0.0
            return 4
    return 0
akima_type = gsl_interp_type('akima', 5, akima_alloc, akima_init, akima_eval, akima_eval_deriv, akima_eval_deriv2, akima_eval_integ, akima_free)
gsl_interp_akima = akima_type
akima_periodic_type = gsl_interp_type('akima-periodic', 5, akima_alloc, akima_init_periodic, akima_eval, akima_eval_deriv, akima_eval_deriv2, akima_eval_integ, akima_free)
gsl_interp_akima_periodic = akima_periodic_type
from .._err import gsl_error
from ..interpolation.inline import gsl_interp_accel_find, gsl_interp_bsearch
