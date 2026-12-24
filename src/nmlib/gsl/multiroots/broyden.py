"""Translated from multiroots/broyden.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multiroot_fsolver_type

class broyden_state_t(_Struct):
    __slots__ = ('H', 'lu', 'permutation', 'v', 'w', 'y', 'p', 'fnew', 'x_trial', 'phi')

    def __init__(self, H=None, lu=None, permutation=None, v=None, w=None, y=None, p=None, fnew=None, x_trial=None, phi=0.0):
        self.H = H
        self.lu = lu
        self.permutation = permutation
        self.v = v
        self.w = w
        self.y = y
        self.p = p
        self.fnew = fnew
        self.x_trial = x_trial
        self.phi = phi

    def copy(self):
        return broyden_state_t(self.H, self.lu, self.permutation, self.v, self.w, self.y, self.p, self.fnew, self.x_trial, self.phi)

def enorm(f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        e2 += fi * fi
    return _sqrt(e2)

def broyden_alloc(vstate, n):
    state = _ps(vstate, broyden_state_t)
    m = gsl_matrix_calloc(n, n)
    if m is None:
        gsl_error('failed to allocate space for lu', 8)
        return 8
    state.lu = m
    perm = gsl_permutation_calloc(n)
    if perm is None:
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for permutation', 8)
        return 8
    state.permutation = perm
    H = gsl_matrix_calloc(n, n)
    if H is None:
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for d', 8)
        return 8
    state.H = H
    v = gsl_vector_calloc(n)
    if v is None:
        gsl_matrix_free(H)
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for v', 8)
        return 8
    state.v = v
    w = gsl_vector_calloc(n)
    if w is None:
        gsl_vector_free(v)
        gsl_matrix_free(H)
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for w', 8)
        return 8
    state.w = w
    y = gsl_vector_calloc(n)
    if y is None:
        gsl_vector_free(w)
        gsl_vector_free(v)
        gsl_matrix_free(H)
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for y', 8)
        return 8
    state.y = y
    fnew = gsl_vector_calloc(n)
    if fnew is None:
        gsl_vector_free(y)
        gsl_vector_free(w)
        gsl_vector_free(v)
        gsl_matrix_free(H)
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for fnew', 8)
        return 8
    state.fnew = fnew
    x_trial = gsl_vector_calloc(n)
    if x_trial is None:
        gsl_vector_free(fnew)
        gsl_vector_free(y)
        gsl_vector_free(w)
        gsl_vector_free(v)
        gsl_matrix_free(H)
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for x_trial', 8)
        return 8
    state.x_trial = x_trial
    p = gsl_vector_calloc(n)
    if p is None:
        gsl_vector_free(x_trial)
        gsl_vector_free(fnew)
        gsl_vector_free(y)
        gsl_vector_free(w)
        gsl_vector_free(v)
        gsl_matrix_free(H)
        gsl_permutation_free(perm)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for p', 8)
        return 8
    state.p = p
    return 0

def broyden_set(vstate, function, x, f, dx):
    state = _ps(vstate, broyden_state_t)
    n = function.n
    signum = [0]
    function.f(x, function.params, f)
    gsl_multiroot_fdjacobian(function, x, f, 1.4901161193847656e-08, state.lu)
    gsl_linalg_LU_decomp(state.lu, state.permutation, (signum, 0))
    gsl_linalg_LU_invert(state.lu, state.permutation, state.H)
    for i in range(n):
        for j in range(n):
            gsl_matrix_set(state.H, i, j, -state.H.data[0][state.H.data[1] + i * state.H.tda + j])
    for i in range(n):
        gsl_vector_set(dx, i, 0.0)
    state.phi = enorm(f)
    return 0

class _Goto_new_step(Exception):
    pass

def broyden_iterate(vstate, function, x, f, dx):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                state = _ps(vstate, broyden_state_t)
                H = state.H
                p = state.p
                y = state.y
                v = state.v
                w = state.w
                fnew = state.fnew
                x_trial = state.x_trial
                lu = state.lu
                perm = state.permutation
                n = function.n
                if state.phi == 0.0:
                    gsl_vector_set_zero(dx)
                    return 0
                for i in range(n):
                    sum = 0.0
                    for j in range(n):
                        sum += H.data[0][H.data[1] + i * H.tda + j] * f.data[0][f.data[1] + j * f.stride]
                    gsl_vector_set(p, i, sum)
                t = 1.0
                iter = 0
                phi0 = state.phi
            if _pc1 <= 1:
                for i in range(n):
                    pi = p.data[0][p.data[1] + i * p.stride]
                    xi = x.data[0][x.data[1] + i * x.stride]
                    gsl_vector_set(x_trial, i, xi + t * pi)
                status = function.f(x_trial, function.params, fnew)
                if status != 0:
                    return 9
                phi1 = enorm(fnew)
                iter += 1
                if (phi1 > phi0 and iter < 10) and t > 0.1:
                    theta = phi1 / phi0 if phi0 else _fdiv(phi1, phi0)
                    t *= _fdiv(_sqrt(1.0 + 6.0 * theta) - 1.0, 3.0 * theta)
                    raise _Goto_new_step
                if phi1 > phi0:
                    signum = [0]
                    gsl_multiroot_fdjacobian(function, x, f, 1.4901161193847656e-08, lu)
                    for i in range(n):
                        for j in range(n):
                            gsl_matrix_set(lu, i, j, -lu.data[0][lu.data[1] + i * lu.tda + j])
                    gsl_linalg_LU_decomp(lu, perm, (signum, 0))
                    gsl_linalg_LU_invert(lu, perm, H)
                    gsl_linalg_LU_solve(lu, perm, f, p)
                    t = 1.0
                    for i in range(n):
                        pi = p.data[0][p.data[1] + i * p.stride]
                        xi = x.data[0][x.data[1] + i * x.stride]
                        gsl_vector_set(x_trial, i, xi + t * pi)
                    status = function.f(x_trial, function.params, fnew)
                    if status != 0:
                        return 9
                    phi1 = enorm(fnew)
                for i in range(n):
                    yi = fnew.data[0][fnew.data[1] + i * fnew.stride] - f.data[0][f.data[1] + i * f.stride]
                    gsl_vector_set(y, i, yi)
                for i in range(n):
                    sum = 0.0
                    for j in range(n):
                        sum += H.data[0][H.data[1] + i * H.tda + j] * y.data[0][y.data[1] + j * y.stride]
                    gsl_vector_set(v, i, sum)
                lambda_ = 0.0
                for i in range(n):
                    lambda_ += p.data[0][p.data[1] + i * p.stride] * v.data[0][v.data[1] + i * v.stride]
                if lambda_ == 0.0:
                    gsl_error('approximation to Jacobian has collapsed', 12)
                    return 12
                for i in range(n):
                    vi = v.data[0][v.data[1] + i * v.stride] + t * p.data[0][p.data[1] + i * p.stride]
                    gsl_vector_set(v, i, vi)
                for i in range(n):
                    sum = 0.0
                    for j in range(n):
                        sum += H.data[0][H.data[1] + j * H.tda + i] * p.data[0][p.data[1] + j * p.stride]
                    gsl_vector_set(w, i, sum)
                for i in range(n):
                    vi = v.data[0][v.data[1] + i * v.stride]
                    for j in range(n):
                        wj = w.data[0][w.data[1] + j * w.stride]
                        Hij = H.data[0][H.data[1] + i * H.tda + j] - (vi * wj / lambda_ if lambda_ else _fdiv(vi * wj, lambda_))
                        gsl_matrix_set(H, i, j, Hij)
                gsl_vector_memcpy(f, fnew)
                gsl_vector_memcpy(x, x_trial)
                for i in range(n):
                    pi = p.data[0][p.data[1] + i * p.stride]
                    gsl_vector_set(dx, i, t * pi)
                state.phi = phi1
                return 0
            break
        except _Goto_new_step:
            _pc1 = 1

def broyden_free(vstate):
    state = _ps(vstate, broyden_state_t)
    gsl_matrix_free(state.H)
    gsl_matrix_free(state.lu)
    gsl_permutation_free(state.permutation)
    gsl_vector_free(state.v)
    gsl_vector_free(state.w)
    gsl_vector_free(state.y)
    gsl_vector_free(state.p)
    gsl_vector_free(state.fnew)
    gsl_vector_free(state.x_trial)
broyden_type = gsl_multiroot_fsolver_type('broyden', 80, broyden_alloc, broyden_set, broyden_iterate, broyden_free)
gsl_multiroot_fsolver_broyden = broyden_type
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_invert, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_calloc, gsl_matrix_free
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_set
from ..multiroots.fdjac import gsl_multiroot_fdjacobian
from ..permutation.init import gsl_permutation_calloc, gsl_permutation_free
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
