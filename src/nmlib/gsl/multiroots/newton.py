"""Translated from multiroots/newton.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _ps
from .._types import gsl_multiroot_fdfsolver_type

class newton_state_t(_Struct):
    __slots__ = ('lu', 'permutation')

    def __init__(self, lu=None, permutation=None):
        self.lu = lu
        self.permutation = permutation

    def copy(self):
        return newton_state_t(self.lu, self.permutation)

def newton_alloc(vstate, n):
    state = _ps(vstate, newton_state_t)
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
    return 0

def newton_set(vstate, FDF, x, f, J, dx):
    state = _ps(vstate, newton_state_t)
    n = FDF.n
    state = None
    FDF.fdf(x, FDF.params, f, J)
    for i in range(n):
        gsl_vector_set(dx, i, 0.0)
    return 0

def newton_iterate(vstate, fdf, x, f, J, dx):
    state = _ps(vstate, newton_state_t)
    signum = [0]
    n = fdf.n
    gsl_matrix_memcpy(state.lu, J)
    gsl_linalg_LU_decomp(state.lu, state.permutation, (signum, 0))
    status = gsl_linalg_LU_solve(state.lu, state.permutation, f, dx)
    if status:
        return status
    for i in range(n):
        e = dx.data[0][dx.data[1] + i * dx.stride]
        y = x.data[0][x.data[1] + i * x.stride]
        gsl_vector_set(dx, i, -e)
        gsl_vector_set(x, i, y - e)
    status = fdf.fdf(x, fdf.params, f, J)
    if status != 0:
        return 9
    return 0

def newton_free(vstate):
    state = _ps(vstate, newton_state_t)
    gsl_matrix_free(state.lu)
    gsl_permutation_free(state.permutation)
newton_type = gsl_multiroot_fdfsolver_type('newton', 16, newton_alloc, newton_set, newton_iterate, newton_free)
gsl_multiroot_fdfsolver_newton = newton_type
from .._err import gsl_error
from ..linalg.lu import gsl_linalg_LU_decomp, gsl_linalg_LU_solve
from ..matrix.init import gsl_matrix_calloc, gsl_matrix_free
from ..matrix.copy import gsl_matrix_memcpy
from ..permutation.init import gsl_permutation_calloc, gsl_permutation_free
from ..vector.vector import gsl_vector_get, gsl_vector_set
