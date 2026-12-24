"""Translated from multiroots/dnewton.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_multiroot_fsolver_type

class dnewton_state_t(_Struct):
    __slots__ = ('J', 'lu', 'permutation')

    def __init__(self, J=None, lu=None, permutation=None):
        self.J = J
        self.lu = lu
        self.permutation = permutation

    def copy(self):
        return dnewton_state_t(self.J, self.lu, self.permutation)

def dnewton_alloc(vstate, n):
    state = _ps(vstate, dnewton_state_t)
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
    J = gsl_matrix_calloc(n, n)
    if J is None:
        gsl_permutation_free(p)
        gsl_matrix_free(m)
        gsl_error('failed to allocate space for d', 8)
        return 8
    state.J = J
    return 0

def dnewton_set(vstate, function, x, f, dx):
    state = _ps(vstate, dnewton_state_t)
    n = function.n
    status = function.f(x, function.params, f)
    if status:
        return status
    status = gsl_multiroot_fdjacobian(function, x, f, 1.4901161193847656e-08, state.J)
    if status:
        return status
    for i in range(n):
        gsl_vector_set(dx, i, 0.0)
    return 0

def dnewton_iterate(vstate, function, x, f, dx):
    state = _ps(vstate, dnewton_state_t)
    signum = [0]
    n = function.n
    gsl_matrix_memcpy(state.lu, state.J)
    status = gsl_linalg_LU_decomp(state.lu, state.permutation, (signum, 0))
    if status:
        return status
    status = gsl_linalg_LU_solve(state.lu, state.permutation, f, dx)
    if status:
        return status
    for i in range(n):
        e = dx.data[0][dx.data[1] + i * dx.stride]
        y = x.data[0][x.data[1] + i * x.stride]
        gsl_vector_set(dx, i, -e)
        gsl_vector_set(x, i, y - e)
    status = function.f(x, function.params, f)
    if status != 0:
        return 9
    gsl_multiroot_fdjacobian(function, x, f, 1.4901161193847656e-08, state.J)
    return 0

def dnewton_free(vstate):
    state = _ps(vstate, dnewton_state_t)
    gsl_matrix_free(state.J)
    gsl_matrix_free(state.lu)
    gsl_permutation_free(state.permutation)
dnewton_type = gsl_multiroot_fsolver_type('dnewton', 24, dnewton_alloc, dnewton_set, dnewton_iterate, dnewton_free)
gsl_multiroot_fsolver_dnewton = dnewton_type
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_calloc, gsl_matrix_free
from ..matrix.copy import gsl_matrix_memcpy
from ..multiroots.fdjac import gsl_multiroot_fdjacobian
from ..permutation.init import gsl_permutation_calloc, gsl_permutation_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
