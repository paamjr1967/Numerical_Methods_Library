"""Translated from interpolation/poly.c of the GNU Scientific Library 2.9.
Copyright (C) 2001 DAN, HO-JIN
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _pow, _ps
from .._types import gsl_interp_type

class polynomial_state_t(_Struct):
    __slots__ = ('d', 'coeff', 'work')

    def __init__(self, d=None, coeff=None, work=None):
        self.d = d
        self.coeff = coeff
        self.work = work

    def copy(self):
        return polynomial_state_t(self.d, self.coeff, self.work)

def polynomial_alloc(size):
    state = polynomial_state_t()
    if state is None:
        gsl_error('failed to allocate space for polynomial state', 8)
        return None
    state.d = ([0.0] * size, 0)
    if state.d is None:
        gsl_error('failed to allocate space for d', 8)
        return None
    state.coeff = ([0.0] * size, 0)
    if state.coeff is None:
        gsl_error('failed to allocate space for d', 8)
        return None
    state.work = ([0.0] * size, 0)
    if state.work is None:
        gsl_error('failed to allocate space for d', 8)
        return None
    return state

def polynomial_init(vstate, xa, ya, size):
    state = _ps(vstate, polynomial_state_t)
    status = gsl_poly_dd_init(state.d, xa, ya, size)
    return status

def polynomial_eval(vstate, xa, ya, size, x, acc, y):
    state = _ps(vstate, polynomial_state_t)
    y[0][y[1]] = gsl_poly_dd_eval(state.d, xa, size, x)
    return 0

def polynomial_deriv(vstate, xa, ya, size, x, acc, y):
    state = _ps(vstate, polynomial_state_t)
    gsl_poly_dd_taylor(state.coeff, x, state.d, xa, size, state.work)
    y[0][y[1]] = state.coeff[0][state.coeff[1] + 1]
    return 0

def polynomial_deriv2(vstate, xa, ya, size, x, acc, y):
    state = _ps(vstate, polynomial_state_t)
    gsl_poly_dd_taylor(state.coeff, x, state.d, xa, size, state.work)
    y[0][y[1]] = 2.0 * state.coeff[0][state.coeff[1] + 2]
    return 0

def polynomial_integ(vstate, xa, ya, size, acc, a, b, result):
    state = _ps(vstate, polynomial_state_t)
    gsl_poly_dd_taylor(state.coeff, 0.0, state.d, xa, size, state.work)
    sum = state.coeff[0][state.coeff[1]] * (b - a)
    for i in range(1, size):
        sum += _fdiv(state.coeff[0][state.coeff[1] + i] * (_pow(b, float(i + 1)) - _pow(a, float(i + 1))), i + 1.0)
    result[0][result[1]] = sum
    return 0

def polynomial_free(vstate):
    state = _ps(vstate, polynomial_state_t)
polynomial_type = gsl_interp_type('polynomial', 3, polynomial_alloc, polynomial_init, polynomial_eval, polynomial_deriv, polynomial_deriv2, polynomial_integ, polynomial_free)
gsl_interp_polynomial = polynomial_type
from .._err import gsl_error
from ..poly.eval import gsl_poly_dd_eval
from ..poly.dd import gsl_poly_dd_init, gsl_poly_dd_taylor
