"""Translated from multimin/steepest_descent.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Fabrice Rossi
Modified by Brian Gough to use single iteration structure
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps
from .._types import gsl_multimin_fdfminimizer_type

class steepest_descent_state_t(_Struct):
    __slots__ = ('step', 'max_step', 'tol', 'x1', 'g1')

    def __init__(self, step=0.0, max_step=0.0, tol=0.0, x1=None, g1=None):
        self.step = step
        self.max_step = max_step
        self.tol = tol
        self.x1 = x1
        self.g1 = g1

    def copy(self):
        return steepest_descent_state_t(self.step, self.max_step, self.tol, self.x1, self.g1)

def steepest_descent_alloc(vstate, n):
    state = _ps(vstate, steepest_descent_state_t)
    state.x1 = gsl_vector_alloc(n)
    if state.x1 is None:
        gsl_error('failed to allocate space for x1', 8)
        return 8
    state.g1 = gsl_vector_alloc(n)
    if state.g1 is None:
        gsl_vector_free(state.x1)
        gsl_error('failed to allocate space for g1', 8)
        return 8
    return 0

def steepest_descent_set(vstate, fdf, x, f, gradient, step_size, tol):
    state = _ps(vstate, steepest_descent_state_t)
    fdf.fdf(x, fdf.params, f, gradient)
    state.step = step_size
    state.max_step = step_size
    state.tol = tol
    return 0

def steepest_descent_free(vstate):
    state = _ps(vstate, steepest_descent_state_t)
    gsl_vector_free(state.x1)
    gsl_vector_free(state.g1)

def steepest_descent_restart(vstate):
    state = _ps(vstate, steepest_descent_state_t)
    state.step = state.max_step
    return 0

class _Goto_trial(Exception):
    pass

def steepest_descent_iterate(vstate, fdf, x, f, gradient, dx):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                state = _ps(vstate, steepest_descent_state_t)
                x1 = state.x1
                g1 = state.g1
                f0 = f[0][f[1]]
                f1 = [0.0]
                step = state.step
                tol = state.tol
                failed = 0
                gnorm = gsl_blas_dnrm2(gradient)
                if gnorm == 0.0:
                    gsl_vector_set_zero(dx)
                    return 27
            if _pc1 <= 1:
                gsl_vector_set_zero(dx)
                gsl_blas_daxpy(-step / gnorm if gnorm else _fdiv(-step, gnorm), gradient, dx)
                gsl_vector_memcpy(x1, x)
                gsl_blas_daxpy(1.0, dx, x1)
                if gsl_vector_equal(x, x1):
                    return 27
                fdf.fdf(x1, fdf.params, (f1, 0), g1)
                if f1[0] > f0:
                    failed = 1
                    step *= tol
                    raise _Goto_trial
                if failed:
                    step *= tol
                else:
                    step *= 2.0
                state.step = step
                gsl_vector_memcpy(x, x1)
                gsl_vector_memcpy(gradient, g1)
                f[0][f[1]] = f1[0]
                return 0
            break
        except _Goto_trial:
            _pc1 = 1
steepest_descent_type = gsl_multimin_fdfminimizer_type('steepest_descent', 40, steepest_descent_alloc, steepest_descent_set, steepest_descent_iterate, steepest_descent_restart, steepest_descent_free)
gsl_multimin_fdfminimizer_steepest_descent = steepest_descent_type
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dnrm2
from .._err import gsl_error
from ..vector.init import gsl_vector_alloc, gsl_vector_free, gsl_vector_set_zero
from ..vector.prop import gsl_vector_equal
from ..vector.copy import gsl_vector_memcpy
