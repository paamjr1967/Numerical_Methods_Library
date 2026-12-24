"""Translated from ode-initval/gear1.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv_step_type

class gear1_state_t(_Struct):
    __slots__ = ('k', 'y0', 'y0_orig', 'y_onestep')

    def __init__(self, k=None, y0=None, y0_orig=None, y_onestep=None):
        self.k = k
        self.y0 = y0
        self.y0_orig = y0_orig
        self.y_onestep = y_onestep

    def copy(self):
        return gear1_state_t(self.k, self.y0, self.y0_orig, self.y_onestep)

def gear1_alloc(dim):
    state = gear1_state_t()
    if state is None:
        gsl_error('failed to allocate space for gear1_state', 8)
        return None
    state.k = ([0.0] * dim, 0)
    if state.k is None:
        gsl_error('failed to allocate space for k', 8)
        return None
    state.y0 = ([0.0] * dim, 0)
    if state.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    state.y0_orig = ([0.0] * dim, 0)
    if state.y0_orig is None:
        gsl_error('failed to allocate space for y0_orig', 8)
        return None
    state.y_onestep = ([0.0] * dim, 0)
    if state.y_onestep is None:
        gsl_error('failed to allocate space for y_onestep', 8)
        return None
    return state

def gear1_step(y, state, h, t, dim, sys):
    y_b, y_o = y or _N
    iter_steps = 3
    y0 = state.y0
    y0_b, y0_o = y0 or _N
    k = state.k
    k_b, k_o = k or _N
    for nu in range(iter_steps):
        s = sys.function(t + h, y, k, sys.params)
        if s != 0:
            return s
        for i in range(dim):
            y_b[y_o + i] = y0_b[y0_o + i] + h * k_b[k_o + i]
    return 0

def gear1_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, gear1_state_t)
    y0 = state.y0
    y0_orig = state.y0_orig
    y_onestep = state.y_onestep
    y_onestep_b, y_onestep_o = y_onestep or _N
    _cpy(y0, y, dim)
    _cpy(y0_orig, y, dim)
    _cpy(y_onestep, y, dim)
    s = gear1_step(y_onestep, state, h, t, dim, sys)
    if s != 0:
        return s
    s = gear1_step(y, state, h / 2.0, t, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    _cpy(y0, y, dim)
    s = gear1_step(y, state, h / 2.0, t + h / 2.0, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y0_orig, dim)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = 4.0 * (y_b[y_o + i] - y_onestep_b[y_onestep_o + i])
    return 0

def gear1_reset(vstate, dim):
    state = _ps(vstate, gear1_state_t)
    _fill(state.y_onestep, dim, 0.0)
    _fill(state.y0_orig, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    _fill(state.k, dim, 0.0)
    return 0

def gear1_order(vstate):
    state = _ps(vstate, gear1_state_t)
    state = None
    return 1

def gear1_free(vstate):
    state = _ps(vstate, gear1_state_t)
gear1_type = gsl_odeiv_step_type('gear1', 0, 1, gear1_alloc, gear1_apply, gear1_reset, gear1_order, gear1_free)
gsl_odeiv_step_gear1 = gear1_type
from .._err import gsl_error
