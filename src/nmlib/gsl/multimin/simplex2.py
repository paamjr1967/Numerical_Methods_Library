"""Translated from multimin/simplex2.c of the GNU Scientific Library 2.9.
Copyright (C) 2007, 2008, 2009 Brian Gough
Copyright (C) 2002 Tuomo Keskitalo, Ivo Alxneit
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _cos, _fdiv, _ps, _sin, _sqrt
from .._types import gsl_multimin_fminimizer_type

class nmsimplex_state_t(_Struct):
    __slots__ = ('x1', 'y1', 'ws1', 'ws2', 'center', 'delta', 'xmc', 'S2', 'count')

    def __init__(self, x1=None, y1=None, ws1=None, ws2=None, center=None, delta=None, xmc=None, S2=0.0, count=0):
        self.x1 = x1
        self.y1 = y1
        self.ws1 = ws1
        self.ws2 = ws2
        self.center = center
        self.delta = delta
        self.xmc = xmc
        self.S2 = S2
        self.count = count

    def copy(self):
        return nmsimplex_state_t(self.x1, self.y1, self.ws1, self.ws2, self.center, self.delta, self.xmc, self.S2, self.count)

def try_corner_move(coeff, state, corner, xc, f):
    x1 = state.x1
    P = x1.size1
    alpha = _fdiv((1.0 - coeff) * P, P - 1.0)
    beta = _fdiv(P * coeff - 1.0, P - 1.0)
    row = gsl_matrix_const_row(x1, corner)
    gsl_vector_memcpy(xc, state.center)
    gsl_blas_dscal(alpha, xc)
    gsl_blas_daxpy(beta, row.vector, xc)
    newval = f.f(xc, f.params)
    return newval

def update_point(state, i, x, val):
    x_orig = gsl_matrix_const_row(state.x1, i)
    P = state.x1.size1
    gsl_vector_memcpy(state.delta, x)
    gsl_blas_daxpy(-1.0, x_orig.vector, state.delta)
    gsl_vector_memcpy(state.xmc, x_orig.vector)
    gsl_blas_daxpy(-1.0, state.center, state.xmc)
    d = gsl_blas_dnrm2(state.delta)
    xmcd = [0.0]
    gsl_blas_ddot(state.xmc, state.delta, (xmcd, 0))
    state.S2 += (2.0 / P if P else _fdiv(2.0, P)) * xmcd[0] + ((P - 1.0) / P if P else _fdiv(P - 1.0, P)) * (d * d / P if P else _fdiv(d * d, P))
    alpha = 1.0 / P if P else _fdiv(1.0, P)
    gsl_blas_daxpy(-alpha, x_orig.vector, state.center)
    gsl_blas_daxpy(alpha, x, state.center)
    gsl_matrix_set_row(state.x1, i, x)
    gsl_vector_set(state.y1, i, val)

def contract_by_best(state, best, xc, f):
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
    compute_center(state, state.center)
    compute_size(state, state.center)
    return status

def compute_center(state, center):
    x1 = state.x1
    P = x1.size1
    gsl_vector_set_zero(center)
    for i in range(P):
        row = gsl_matrix_const_row(x1, i)
        gsl_blas_daxpy(1.0, row.vector, center)
    alpha = 1.0 / P if P else _fdiv(1.0, P)
    gsl_blas_dscal(alpha, center)
    return 0

def compute_size(state, center):
    s = state.ws1
    x1 = state.x1
    P = x1.size1
    ss = 0.0
    for i in range(P):
        gsl_matrix_get_row(s, x1, i)
        gsl_blas_daxpy(-1.0, center, s)
        t = gsl_blas_dnrm2(s)
        ss += t * t
    state.S2 = ss / P if P else _fdiv(ss, P)
    return _sqrt(ss / P if P else _fdiv(ss, P))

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
    state.center = gsl_vector_alloc(n)
    if state.center is None:
        gsl_matrix_free(state.x1)
        gsl_vector_free(state.y1)
        gsl_vector_free(state.ws1)
        gsl_vector_free(state.ws2)
        gsl_error('failed to allocate space for center', 8)
        return 8
    state.delta = gsl_vector_alloc(n)
    if state.delta is None:
        gsl_matrix_free(state.x1)
        gsl_vector_free(state.y1)
        gsl_vector_free(state.ws1)
        gsl_vector_free(state.ws2)
        gsl_vector_free(state.center)
        gsl_error('failed to allocate space for delta', 8)
        return 8
    state.xmc = gsl_vector_alloc(n)
    if state.xmc is None:
        gsl_matrix_free(state.x1)
        gsl_vector_free(state.y1)
        gsl_vector_free(state.ws1)
        gsl_vector_free(state.ws2)
        gsl_vector_free(state.center)
        gsl_vector_free(state.delta)
        gsl_error('failed to allocate space for xmc', 8)
        return 8
    state.count = 0
    return 0

def nmsimplex_free(vstate):
    state = _ps(vstate, nmsimplex_state_t)
    gsl_matrix_free(state.x1)
    gsl_vector_free(state.y1)
    gsl_vector_free(state.ws1)
    gsl_vector_free(state.ws2)
    gsl_vector_free(state.center)
    gsl_vector_free(state.delta)
    gsl_vector_free(state.xmc)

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
        xi = x.data[0][x.data[1] + i * x.stride]
        si = step_size.data[0][step_size.data[1] + i * step_size.stride]
        gsl_vector_set(xtemp, i, xi + si)
        val = f.f(xtemp, f.params)
        if not gsl_finite(val):
            gsl_error('non-finite function value encountered', 9)
            return 9
        gsl_matrix_set_row(state.x1, i + 1, xtemp)
        gsl_vector_set(state.y1, i + 1, val)
    compute_center(state, state.center)
    size[0][size[1]] = compute_size(state, state.center)
    state.count = state.count + 1 & 18446744073709551615
    return 0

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
    val = try_corner_move(-1.0, state, hi, xc, f)
    if gsl_finite(val) and val < y1.data[0][y1.data[1] + lo * y1.stride]:
        val2 = try_corner_move(-2.0, state, hi, xc2, f)
        if gsl_finite(val2) and val2 < y1.data[0][y1.data[1] + lo * y1.stride]:
            update_point(state, hi, xc2, val2)
        else:
            update_point(state, hi, xc, val)
    elif not gsl_finite(val) or val > y1.data[0][y1.data[1] + s_hi * y1.stride]:
        if gsl_finite(val) and val <= y1.data[0][y1.data[1] + hi * y1.stride]:
            update_point(state, hi, xc, val)
        val2 = try_corner_move(0.5, state, hi, xc2, f)
        if gsl_finite(val2) and val2 <= y1.data[0][y1.data[1] + hi * y1.stride]:
            update_point(state, hi, xc2, val2)
        else:
            status = contract_by_best(state, lo, xc, f)
            if status != 0:
                gsl_error('contraction failed', 5)
                return 5
    else:
        update_point(state, hi, xc, val)
    lo = gsl_vector_min_index(y1)
    gsl_matrix_get_row(x, x1, lo)
    fval[0][fval[1]] = y1.data[0][y1.data[1] + lo * y1.stride]
    S2 = state.S2
    if S2 > 0.0:
        size[0][size[1]] = _sqrt(S2)
    else:
        size[0][size[1]] = compute_size(state, state.center)
    return 0

def ran_unif(seed):
    s = seed[0][seed[1]]
    seed[0][seed[1]] = s * 69069 + 1 & 18446744073709551615 & 4294967295
    return seed[0][seed[1]] / 4294967296.0

def nmsimplex_set_rand(vstate, f, x, size, step_size):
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
    m = gsl_matrix_submatrix(state.x1, 1, 0, x.size, x.size)
    seed = [state.count ^ 305419896]
    ran_unif((seed, 0))
    gsl_matrix_set_identity(m.matrix)
    for i in range(x.size):
        s = ran_unif((seed, 0))
        if s > 0.5:
            gsl_matrix_set(m.matrix, i, i, -1.0)
    for i in range(x.size):
        for j in range(i + 1, x.size):
            angle = 6.283185307179586 * ran_unif((seed, 0))
            c = _cos(angle)
            s = _sin(angle)
            c_i = gsl_matrix_column(m.matrix, i)
            c_j = gsl_matrix_column(m.matrix, j)
            gsl_blas_drot(c_i.vector, c_j.vector, c, s)
    for i in range(x.size):
        x_i = x.data[0][x.data[1] + i * x.stride]
        s_i = step_size.data[0][step_size.data[1] + i * step_size.stride]
        c_i = gsl_matrix_column(m.matrix, i)
        for j in range(x.size):
            x_ij = c_i.vector.data[0][c_i.vector.data[1] + j * c_i.vector.stride]
            gsl_vector_set(c_i.vector, j, x_i + s_i * x_ij)
    for i in range(x.size):
        r_i = gsl_matrix_row(m.matrix, i)
        val = f.f(r_i.vector, f.params)
        if not gsl_finite(val):
            gsl_error('non-finite function value encountered', 9)
            return 9
        gsl_vector_set(state.y1, i + 1, val)
    compute_center(state, state.center)
    size[0][size[1]] = compute_size(state, state.center)
    state.count = state.count + 1 & 18446744073709551615
    return 0
nmsimplex_type = gsl_multimin_fminimizer_type('nmsimplex2', 72, nmsimplex_alloc, nmsimplex_set, nmsimplex_iterate, nmsimplex_free)
gsl_multimin_fminimizer_nmsimplex2 = nmsimplex_type
nmsimplex2rand_type = gsl_multimin_fminimizer_type('nmsimplex2rand', 72, nmsimplex_alloc, nmsimplex_set_rand, nmsimplex_iterate, nmsimplex_free)
gsl_multimin_fminimizer_nmsimplex2rand = nmsimplex2rand_type
from ..blas.blas import gsl_blas_daxpy, gsl_blas_ddot, gsl_blas_dnrm2, gsl_blas_drot, gsl_blas_dscal
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free, gsl_matrix_set_identity
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_row, gsl_matrix_row
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..matrix.getset import gsl_matrix_get_row, gsl_matrix_set_row
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.minmax import gsl_vector_min_index
