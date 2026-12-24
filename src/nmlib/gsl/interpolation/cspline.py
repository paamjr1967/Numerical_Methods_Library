"""Translated from interpolation/cspline.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001, 2002, 2004 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _fdiv, _ps
from .._types import gsl_interp_type

class cspline_state_t(_Struct):
    __slots__ = ('c', 'g', 'diag', 'offdiag')

    def __init__(self, c=None, g=None, diag=None, offdiag=None):
        self.c = c
        self.g = g
        self.diag = diag
        self.offdiag = offdiag

    def copy(self):
        return cspline_state_t(self.c, self.g, self.diag, self.offdiag)

def integ_eval(ai, bi, ci, di, xi, a, b):
    r1 = a - xi
    r2 = b - xi
    r12 = r1 + r2
    bterm = 0.5 * bi * r12
    cterm = 0.3333333333333333 * ci * (r1 * r1 + r2 * r2 + r1 * r2)
    dterm = 0.25 * di * r12 * (r1 * r1 + r2 * r2)
    return (b - a) * (ai + bterm + cterm + dterm)

def cspline_alloc(size):
    state = cspline_state_t()
    if state is None:
        gsl_error('failed to allocate space for state', 8)
        return None
    state.c = ([0.0] * size, 0)
    if state.c is None:
        gsl_error('failed to allocate space for c', 8)
        return None
    state.g = ([0.0] * size, 0)
    if state.g is None:
        gsl_error('failed to allocate space for g', 8)
        return None
    state.diag = ([0.0] * size, 0)
    if state.diag is None:
        gsl_error('failed to allocate space for diag', 8)
        return None
    state.offdiag = ([0.0] * size, 0)
    if state.offdiag is None:
        gsl_error('failed to allocate space for offdiag', 8)
        return None
    return state

def cspline_init(vstate, xa, ya, size):
    xa_b, xa_o = xa or _N
    ya_b, ya_o = ya or _N
    state = _ps(vstate, cspline_state_t)
    num_points = size
    max_index = num_points - 1 & 18446744073709551615
    sys_size = max_index - 1 & 18446744073709551615
    state.c[0][state.c[1]] = 0.0
    state.c[0][state.c[1] + max_index] = 0.0
    for i in range(sys_size):
        h_i = xa_b[xa_o + (i + 1)] - xa_b[xa_o + i]
        h_ip1 = xa_b[xa_o + (i + 2)] - xa_b[xa_o + (i + 1)]
        ydiff_i = ya_b[ya_o + (i + 1)] - ya_b[ya_o + i]
        ydiff_ip1 = ya_b[ya_o + (i + 2)] - ya_b[ya_o + (i + 1)]
        g_i = (1.0 / h_i if h_i else _fdiv(1.0, h_i)) if h_i != 0.0 else 0.0
        g_ip1 = (1.0 / h_ip1 if h_ip1 else _fdiv(1.0, h_ip1)) if h_ip1 != 0.0 else 0.0
        state.offdiag[0][state.offdiag[1] + i] = h_ip1
        state.diag[0][state.diag[1] + i] = 2.0 * (h_ip1 + h_i)
        state.g[0][state.g[1] + i] = 3.0 * (ydiff_ip1 * g_ip1 - ydiff_i * g_i)
    if sys_size == 1:
        state.c[0][state.c[1] + 1] = _fdiv(state.g[0][state.g[1]], state.diag[0][state.diag[1]])
        return 0
    else:
        g_vec = gsl_vector_view_array(state.g, sys_size)
        diag_vec = gsl_vector_view_array(state.diag, sys_size)
        offdiag_vec = gsl_vector_view_array(state.offdiag, sys_size - 1 & 18446744073709551615)
        solution_vec = gsl_vector_view_array((state.c[0], state.c[1] + 1), sys_size)
        status = gsl_linalg_solve_symm_tridiag(diag_vec.vector, offdiag_vec.vector, g_vec.vector, solution_vec.vector)
        return status

def cspline_init_periodic(vstate, xa, ya, size):
    xa_b, xa_o = xa or _N
    ya_b, ya_o = ya or _N
    state = _ps(vstate, cspline_state_t)
    num_points = size
    max_index = num_points - 1 & 18446744073709551615
    sys_size = max_index
    if sys_size == 2:
        h0 = xa_b[xa_o + 1] - xa_b[xa_o]
        h1 = xa_b[xa_o + 2] - xa_b[xa_o + 1]
        A = 2.0 * (h0 + h1)
        B = h0 + h1
        g = [0.0] * 2
        g[0] = 3.0 * (((ya_b[ya_o + 2] - ya_b[ya_o + 1]) / h1 if h1 else _fdiv(ya_b[ya_o + 2] - ya_b[ya_o + 1], h1)) - ((ya_b[ya_o + 1] - ya_b[ya_o]) / h0 if h0 else _fdiv(ya_b[ya_o + 1] - ya_b[ya_o], h0)))
        g[1] = 3.0 * (((ya_b[ya_o + 1] - ya_b[ya_o + 2]) / h0 if h0 else _fdiv(ya_b[ya_o + 1] - ya_b[ya_o + 2], h0)) - ((ya_b[ya_o + 2] - ya_b[ya_o + 1]) / h1 if h1 else _fdiv(ya_b[ya_o + 2] - ya_b[ya_o + 1], h1)))
        det = 3.0 * (h0 + h1) * (h0 + h1)
        state.c[0][state.c[1] + 1] = (A * g[0] - B * g[1]) / det if det else _fdiv(A * g[0] - B * g[1], det)
        state.c[0][state.c[1] + 2] = (-B * g[0] + A * g[1]) / det if det else _fdiv(-B * g[0] + A * g[1], det)
        state.c[0][state.c[1]] = state.c[0][state.c[1] + 2]
        return 0
    else:
        for i in range(sys_size - 1 & 18446744073709551615):
            h_i = xa_b[xa_o + (i + 1)] - xa_b[xa_o + i]
            h_ip1 = xa_b[xa_o + (i + 2)] - xa_b[xa_o + (i + 1)]
            ydiff_i = ya_b[ya_o + (i + 1)] - ya_b[ya_o + i]
            ydiff_ip1 = ya_b[ya_o + (i + 2)] - ya_b[ya_o + (i + 1)]
            g_i = (1.0 / h_i if h_i else _fdiv(1.0, h_i)) if h_i != 0.0 else 0.0
            g_ip1 = (1.0 / h_ip1 if h_ip1 else _fdiv(1.0, h_ip1)) if h_ip1 != 0.0 else 0.0
            state.offdiag[0][state.offdiag[1] + i] = h_ip1
            state.diag[0][state.diag[1] + i] = 2.0 * (h_ip1 + h_i)
            state.g[0][state.g[1] + i] = 3.0 * (ydiff_ip1 * g_ip1 - ydiff_i * g_i)
        else:
            i = max(0, sys_size - 1 & 18446744073709551615)
        i = sys_size - 1 & 18446744073709551615
        h_i = xa_b[xa_o + (i + 1)] - xa_b[xa_o + i]
        h_ip1 = xa_b[xa_o + 1] - xa_b[xa_o]
        ydiff_i = ya_b[ya_o + (i + 1)] - ya_b[ya_o + i]
        ydiff_ip1 = ya_b[ya_o + 1] - ya_b[ya_o]
        g_i = (1.0 / h_i if h_i else _fdiv(1.0, h_i)) if h_i != 0.0 else 0.0
        g_ip1 = (1.0 / h_ip1 if h_ip1 else _fdiv(1.0, h_ip1)) if h_ip1 != 0.0 else 0.0
        state.offdiag[0][state.offdiag[1] + i] = h_ip1
        state.diag[0][state.diag[1] + i] = 2.0 * (h_ip1 + h_i)
        state.g[0][state.g[1] + i] = 3.0 * (ydiff_ip1 * g_ip1 - ydiff_i * g_i)
        g_vec = gsl_vector_view_array(state.g, sys_size)
        diag_vec = gsl_vector_view_array(state.diag, sys_size)
        offdiag_vec = gsl_vector_view_array(state.offdiag, sys_size)
        solution_vec = gsl_vector_view_array((state.c[0], state.c[1] + 1), sys_size)
        status = gsl_linalg_solve_symm_cyc_tridiag(diag_vec.vector, offdiag_vec.vector, g_vec.vector, solution_vec.vector)
        state.c[0][state.c[1]] = state.c[0][state.c[1] + max_index]
        return status

def cspline_free(vstate):
    state = _ps(vstate, cspline_state_t)

def coeff_calc(c_array, dy, dx, index, b, c, d):
    c_array_b, c_array_o = c_array or _N
    c_i = c_array_b[c_array_o + index]
    c_ip1 = c_array_b[c_array_o + (index + 1)]
    b[0][b[1]] = (dy / dx if dx else _fdiv(dy, dx)) - dx * (c_ip1 + 2.0 * c_i) / 3.0
    c[0][c[1]] = c_i
    d[0][d[1]] = _fdiv(c_ip1 - c_i, 3.0 * dx)

def cspline_eval(vstate, x_array, y_array, size, x, a, y):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, cspline_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_hi = x_array_b[x_array_o + (index + 1)]
    x_lo = x_array_b[x_array_o + index]
    dx = x_hi - x_lo
    if dx > 0.0:
        y_lo = y_array_b[y_array_o + index]
        y_hi = y_array_b[y_array_o + (index + 1)]
        dy = y_hi - y_lo
        delx = x - x_lo
        b_i = [0.0]
        c_i = [0.0]
        d_i = [0.0]
        coeff_calc(state.c, dy, dx, index, (b_i, 0), (c_i, 0), (d_i, 0))
        y[0][y[1]] = y_lo + delx * (b_i[0] + delx * (c_i[0] + delx * d_i[0]))
        return 0
    else:
        y[0][y[1]] = 0.0
        return 4

def cspline_eval_deriv(vstate, x_array, y_array, size, x, a, dydx):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, cspline_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_hi = x_array_b[x_array_o + (index + 1)]
    x_lo = x_array_b[x_array_o + index]
    dx = x_hi - x_lo
    if dx > 0.0:
        y_lo = y_array_b[y_array_o + index]
        y_hi = y_array_b[y_array_o + (index + 1)]
        dy = y_hi - y_lo
        delx = x - x_lo
        b_i = [0.0]
        c_i = [0.0]
        d_i = [0.0]
        coeff_calc(state.c, dy, dx, index, (b_i, 0), (c_i, 0), (d_i, 0))
        dydx[0][dydx[1]] = b_i[0] + delx * (2.0 * c_i[0] + 3.0 * d_i[0] * delx)
        return 0
    else:
        dydx[0][dydx[1]] = 0.0
        return 4

def cspline_eval_deriv2(vstate, x_array, y_array, size, x, a, y_pp):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, cspline_state_t)
    if a is not None:
        index = gsl_interp_accel_find(a, x_array, size, x)
    else:
        index = gsl_interp_bsearch(x_array, x, 0, size - 1 & 18446744073709551615)
    x_hi = x_array_b[x_array_o + (index + 1)]
    x_lo = x_array_b[x_array_o + index]
    dx = x_hi - x_lo
    if dx > 0.0:
        y_lo = y_array_b[y_array_o + index]
        y_hi = y_array_b[y_array_o + (index + 1)]
        dy = y_hi - y_lo
        delx = x - x_lo
        b_i = [0.0]
        c_i = [0.0]
        d_i = [0.0]
        coeff_calc(state.c, dy, dx, index, (b_i, 0), (c_i, 0), (d_i, 0))
        y_pp[0][y_pp[1]] = 2.0 * c_i[0] + 6.0 * d_i[0] * delx
        return 0
    else:
        y_pp[0][y_pp[1]] = 0.0
        return 4

def cspline_eval_integ(vstate, x_array, y_array, size, acc, a, b, result):
    x_array_b, x_array_o = x_array or _N
    y_array_b, y_array_o = y_array or _N
    state = _ps(vstate, cspline_state_t)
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
        y_hi = y_array_b[y_array_o + (i + 1)]
        dx = x_hi - x_lo
        dy = y_hi - y_lo
        if dx != 0.0:
            b_i = [0.0]
            c_i = [0.0]
            d_i = [0.0]
            coeff_calc(state.c, dy, dx, i, (b_i, 0), (c_i, 0), (d_i, 0))
            if i == index_a or i == index_b:
                x1 = a if i == index_a else x_lo
                x2 = b if i == index_b else x_hi
                result[0][result[1]] += integ_eval(y_lo, b_i[0], c_i[0], d_i[0], x_lo, x1, x2)
            else:
                result[0][result[1]] += dx * (y_lo + dx * (0.5 * b_i[0] + dx * (c_i[0] / 3.0 + 0.25 * d_i[0] * dx)))
        else:
            result[0][result[1]] = 0.0
            return 4
    return 0
cspline_type = gsl_interp_type('cspline', 3, cspline_alloc, cspline_init, cspline_eval, cspline_eval_deriv, cspline_eval_deriv2, cspline_eval_integ, cspline_free)
gsl_interp_cspline = cspline_type
cspline_periodic_type = gsl_interp_type('cspline-periodic', 2, cspline_alloc, cspline_init_periodic, cspline_eval, cspline_eval_deriv, cspline_eval_deriv2, cspline_eval_integ, cspline_free)
gsl_interp_cspline_periodic = cspline_periodic_type
from .._err import gsl_error
from ..interpolation.inline import gsl_interp_accel_find, gsl_interp_bsearch
from ..linalg.tridiag import gsl_linalg_solve_symm_cyc_tridiag, gsl_linalg_solve_symm_tridiag
from ..vector.view import gsl_vector_view_array
