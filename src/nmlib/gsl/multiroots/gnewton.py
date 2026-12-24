"""Translated from multiroots/gnewton.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import gsl_multiroot_fdfsolver_type

class gnewton_state_t(_Struct):
    __slots__ = ('phi', 'x_trial', 'd', 'lu', 'permutation')

    def __init__(self, phi=0.0, x_trial=None, d=None, lu=None, permutation=None):
        self.phi = phi
        self.x_trial = x_trial
        self.d = d
        self.lu = lu
        self.permutation = permutation

    def copy(self):
        return gnewton_state_t(self.phi, self.x_trial, self.d, self.lu, self.permutation)

def enorm(f):
    e2 = 0.0
    n = f.size
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        e2 += fi * fi
    return _sqrt(e2)

def gnewton_alloc(vstate, n):
    state = _ps(vstate, gnewton_state_t)
    m = gsl_matrix_calloc(n, n)
    if m is None:
        gsl_error('failed to allocate space for lu', 8)
        return 8
    state.lu = m
    p = gsl_permutation_calloc(n)
    if p is None:
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for permutation', 8)
        return 8
    state.permutation = p
    d = gsl_vector_calloc(n)
    if d is None:
        gsl_permutation_free(p)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for d', 8)
        return 8
    state.d = d
    x_trial = gsl_vector_calloc(n)
    if x_trial is None:
        gsl_vector_free(d)
        gsl_permutation_free(p)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for x_trial', 8)
        return 8
    state.x_trial = x_trial
    return 0

def gnewton_set(vstate, FDF, x, f, J, dx):
    state = _ps(vstate, gnewton_state_t)
    n = FDF.n
    FDF.fdf(x, FDF.params, f, J)
    for i in range(n):
        gsl_vector_set(dx, i, 0.0)
    state.phi = enorm(f)
    return 0

class _Goto_new_step(Exception):
    pass

def gnewton_iterate(vstate, fdf, x, f, J, dx):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                state = _ps(vstate, gnewton_state_t)
                signum = [0]
                n = fdf.n
                if state.phi == 0.0:
                    gsl_vector_set_zero(dx)
                    return 0
                gsl_matrix_memcpy(state.lu, J)
                gsl_linalg_LU_decomp(state.lu, state.permutation, (signum, 0))
                status = gsl_linalg_LU_solve(state.lu, state.permutation, f, state.d)
                if status:
                    return status
                t = 1.0
                phi0 = state.phi
            if _pc1 <= 1:
                for i in range(n):
                    di = state.d.data[0][state.d.data[1] + i * state.d.stride]
                    xi = x.data[0][x.data[1] + i * x.stride]
                    gsl_vector_set(state.x_trial, i, xi - t * di)
                status = fdf.f(state.x_trial, fdf.params, f)
                if status != 0:
                    return 9
                phi1 = enorm(f)
                if phi1 > phi0 and t > 2.220446049250313e-16:
                    theta = phi1 / phi0 if phi0 else _fdiv(phi1, phi0)
                    u = _fdiv(_sqrt(1.0 + 6.0 * theta) - 1.0, 3.0 * theta)
                    t *= u
                    raise _Goto_new_step
                gsl_vector_memcpy(x, state.x_trial)
                for i in range(n):
                    di = state.d.data[0][state.d.data[1] + i * state.d.stride]
                    gsl_vector_set(dx, i, -t * di)
                status = fdf.df(x, fdf.params, J)
                if status != 0:
                    return 9
                state.phi = phi1
                return 0
            break
        except _Goto_new_step:
            _pc1 = 1

def gnewton_free(vstate):
    state = _ps(vstate, gnewton_state_t)
    gsl_vector_free(state.d)
    gsl_vector_free(state.x_trial)
    gsl_matrix_free(state.lu)
    gsl_permutation_free(state.permutation)
gnewton_type = gsl_multiroot_fdfsolver_type('gnewton', 40, gnewton_alloc, gnewton_set, gnewton_iterate, gnewton_free)
gsl_multiroot_fdfsolver_gnewton = gnewton_type
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_calloc, gsl_matrix_free
from ..matrix.copy import gsl_matrix_memcpy
from ..permutation.init import gsl_permutation_calloc, gsl_permutation_free
from ..vector.init import gsl_vector_calloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.copy import gsl_vector_memcpy
