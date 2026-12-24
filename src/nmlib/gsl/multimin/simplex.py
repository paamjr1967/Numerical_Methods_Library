"""Translated from multimin/simplex.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 2002 Tuomo Keskitalo, Ivo Alxneit
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_multimin_fminimizer_type

class nmsimplex_state_t(_Struct):
    __slots__ = ('x1', 'y1', 'ws1', 'ws2')

    def __init__(self, x1=None, y1=None, ws1=None, ws2=None):
        self.x1 = x1
        self.y1 = y1
        self.ws1 = ws1
        self.ws2 = ws2

    def copy(self):
        return nmsimplex_state_t(self.x1, self.y1, self.ws1, self.ws2)

def nmsimplex_move_corner(coeff, state, corner, xc, f):
    x1 = state.x1
    for j in range(x1.size2):
        mp = 0.0
        for i in range(x1.size1):
            if i != corner:
                mp += x1.data[0][x1.data[1] + i * x1.tda + j]
        mp = _fdiv(mp, float(x1.size1 - 1 & 18446744073709551615))
        newval = mp - coeff * (mp - x1.data[0][x1.data[1] + corner * x1.tda + j])
        gsl_vector_set(xc, j, newval)
    newval = f.f(xc, f.params)
    return newval

def nmsimplex_contract_by_best(state, best, xc, f):
    x1 = state.x1
    y1 = state.y1
    status = 0
    for i in range(x1.size1):
        if i != best:
            for j in range(x1.size2):
                newval = 0.5 * (x1.data[0][x1.data[1] + i * x1.tda + j] + x1.data[0][x1.data[1] + best * x1.tda + j])
                gsl_matrix_set(x1, i, j, newval)
            gsl_matrix_get_row(xc, x1, i)
            newval = f.f(xc, f.params)
            gsl_vector_set(y1, i, newval)
            if not gsl_finite(newval):
                status = 9
    return status

def nmsimplex_calc_center(state, mp):
    x1 = state.x1
    for j in range(x1.size2):
        val = 0.0
        for i in range(x1.size1):
            val += x1.data[0][x1.data[1] + i * x1.tda + j]
        val = val / x1.size1 if x1.size1 else _fdiv(val, x1.size1)
        gsl_vector_set(mp, j, val)
    return 0

def nmsimplex_size(state):
    s = state.ws1
    mp = state.ws2
    x1 = state.x1
    ss = 0.0
    nmsimplex_calc_center(state, mp)
    for i in range(x1.size1):
        gsl_matrix_get_row(s, x1, i)
        gsl_blas_daxpy(-1.0, mp, s)
        ss += gsl_blas_dnrm2(s)
    return _fdiv(ss, float(x1.size1))

def nmsimplex_alloc(vstate, n):
    state = _ps(vstate, nmsimplex_state_t)
    if n == 0:
        gsl_error('invalid number of parameters specified', 4)
        return 4
    state.x1 = gsl_matrix_alloc(n + 1, n)
    if state.x1 is None:
        gsl_error('failed to allocate space for x1', 8)
        return 8
    state.y1 = gsl_vector_alloc(n + 1)
    if state.y1 is None:
        gsl_matrix_free(state.x1)
        gsl_error('failed to allocate space for y', 8)
        return 8
    state.ws1 = gsl_vector_alloc(n)
    if state.ws1 is None:
        gsl_matrix_free(state.x1)
        gsl_vector_free(state.y1)
        gsl_error('failed to allocate space for ws1', 8)
        return 8
    state.ws2 = gsl_vector_alloc(n)
    if state.ws2 is None:
        gsl_matrix_free(state.x1)
        gsl_vector_free(state.y1)
        gsl_vector_free(state.ws1)
        gsl_error('failed to allocate space for ws2', 8)
        return 8
    return 0

def nmsimplex_set(vstate, f, x, size, step_size):
    state = _ps(vstate, nmsimplex_state_t)
    xtemp = state.ws1
    if xtemp.size != x.size:
        gsl_error('incompatible size of x', 4)
        return 4
    if xtemp.size != step_size.size:
        gsl_error('incompatible size of step_size', 4)
        return 4
    val = f.f(x, f.params)
    if not gsl_finite(val):
        gsl_error('non-finite function value encountered', 9)
        return 9
    gsl_matrix_set_row(state.x1, 0, x)
    gsl_vector_set(state.y1, 0, val)
    for i in range(x.size):
        status = gsl_vector_memcpy(xtemp, x)
        if status != 0:
            gsl_error('vector memcopy failed', 5)
            return 5
        val = xtemp.data[0][xtemp.data[1] + i * xtemp.stride] + step_size.data[0][step_size.data[1] + i * step_size.stride]
        gsl_vector_set(xtemp, i, val)
        val = f.f(xtemp, f.params)
        if not gsl_finite(val):
            gsl_error('non-finite function value encountered', 9)
            return 9
        gsl_matrix_set_row(state.x1, i + 1, xtemp)
        gsl_vector_set(state.y1, i + 1, val)
    size[0][size[1]] = nmsimplex_size(state)
    return 0

def nmsimplex_free(vstate):
    state = _ps(vstate, nmsimplex_state_t)
    gsl_matrix_free(state.x1)
    gsl_vector_free(state.y1)
    gsl_vector_free(state.ws1)
    gsl_vector_free(state.ws2)

def nmsimplex_iterate(vstate, f, x, size, fval):
    state = _ps(vstate, nmsimplex_state_t)
    xc = state.ws1
    xc2 = state.ws2
    y1 = state.y1
    x1 = state.x1
    n = y1.size
    if xc.size != x.size:
        gsl_error('incompatible size of x', 4)
        return 4
    dlo = y1.data[0][y1.data[1] + 0 * y1.stride]
    dhi = dlo
    hi = 0
    lo = 0
    ds_hi = y1.data[0][y1.data[1] + 1 * y1.stride]
    s_hi = 1
    for i in range(1, n):
        val = y1.data[0][y1.data[1] + i * y1.stride]
        if val < dlo:
            dlo = val
            lo = i
        elif val > dhi:
            ds_hi = dhi
            s_hi = hi
            dhi = val
            hi = i
        elif val > ds_hi:
            ds_hi = val
            s_hi = i
    val = nmsimplex_move_corner(-1.0, state, hi, xc, f)
    if gsl_finite(val) and val < y1.data[0][y1.data[1] + lo * y1.stride]:
        val2 = nmsimplex_move_corner(-2.0, state, hi, xc2, f)
        if gsl_finite(val2) and val2 < y1.data[0][y1.data[1] + lo * y1.stride]:
            gsl_matrix_set_row(x1, hi, xc2)
            gsl_vector_set(y1, hi, val2)
        else:
            gsl_matrix_set_row(x1, hi, xc)
            gsl_vector_set(y1, hi, val)
    elif not gsl_finite(val) or val > y1.data[0][y1.data[1] + s_hi * y1.stride]:
        if gsl_finite(val) and val <= y1.data[0][y1.data[1] + hi * y1.stride]:
            gsl_matrix_set_row(x1, hi, xc)
            gsl_vector_set(y1, hi, val)
        val2 = nmsimplex_move_corner(0.5, state, hi, xc2, f)
        if gsl_finite(val2) and val2 <= y1.data[0][y1.data[1] + hi * y1.stride]:
            gsl_matrix_set_row(state.x1, hi, xc2)
            gsl_vector_set(y1, hi, val2)
        else:
            status = nmsimplex_contract_by_best(state, lo, xc, f)
            if status != 0:
                gsl_error('nmsimplex_contract_by_best failed', 5)
                return 5
    else:
        gsl_matrix_set_row(x1, hi, xc)
        gsl_vector_set(y1, hi, val)
    lo = gsl_vector_min_index(y1)
    gsl_matrix_get_row(x, x1, lo)
    fval[0][fval[1]] = y1.data[0][y1.data[1] + lo * y1.stride]
    size[0][size[1]] = nmsimplex_size(state)
    return 0
nmsimplex_type = gsl_multimin_fminimizer_type('nmsimplex', 32, nmsimplex_alloc, nmsimplex_set, nmsimplex_iterate, nmsimplex_free)
gsl_multimin_fminimizer_nmsimplex = nmsimplex_type
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dnrm2
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.getset import gsl_matrix_get_row, gsl_matrix_set_row
from ..vector.init import gsl_vector_alloc, gsl_vector_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.minmax import gsl_vector_min_index
