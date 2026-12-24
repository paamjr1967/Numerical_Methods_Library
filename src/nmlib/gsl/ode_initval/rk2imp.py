"""Translated from ode-initval/rk2imp.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv_step_type

class rk2imp_state_t(_Struct):
    __slots__ = ('Y1', 'y0', 'ytmp', 'y_onestep', 'y0_orig')

    def __init__(self, Y1=None, y0=None, ytmp=None, y_onestep=None, y0_orig=None):
        self.Y1 = Y1
        self.y0 = y0
        self.ytmp = ytmp
        self.y_onestep = y_onestep
        self.y0_orig = y0_orig

    def copy(self):
        return rk2imp_state_t(self.Y1, self.y0, self.ytmp, self.y_onestep, self.y0_orig)

def rk2imp_alloc(dim):
    state = rk2imp_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk2imp_state', 8)
        return None
    state.Y1 = ([0.0] * dim, 0)
    if state.Y1 is None:
        gsl_error('failed to allocate space for Y1', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    state.y0 = ([0.0] * dim, 0)
    if state.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    state.y_onestep = ([0.0] * dim, 0)
    if state.y_onestep is None:
        gsl_error('failed to allocate space for y_onestep', 8)
        return None
    state.y0_orig = ([0.0] * dim, 0)
    if state.y0_orig is None:
        gsl_error('failed to allocate space for y0_orig', 8)
        return None
    return state

def rk2imp_step(y, state, h, t, dim, sys):
    y_b, y_o = y or _N
    y0 = state.y0
    y0_b, y0_o = y0 or _N
    Y1 = state.Y1
    Y1_b, Y1_o = Y1 or _N
    ytmp = state.ytmp
    ytmp_b, ytmp_o = ytmp or _N
    max_iter = 3
    for nu in range(max_iter):
        for i in range(dim):
            ytmp_b[ytmp_o + i] = y0_b[y0_o + i] + 0.5 * h * Y1_b[Y1_o + i]
        s = sys.function(t + 0.5 * h, ytmp, Y1, sys.params)
        if s != 0:
            return s
    for i in range(dim):
        y_b[y_o + i] = y0_b[y0_o + i] + h * Y1_b[Y1_o + i]
    return 0

def rk2imp_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rk2imp_state_t)
    Y1 = state.Y1
    y0 = state.y0
    y_onestep = state.y_onestep
    y_onestep_b, y_onestep_o = y_onestep or _N
    y0_orig = state.y0_orig
    _cpy(y0, y, dim)
    _cpy(y0_orig, y, dim)
    if dydt_in is not None:
        _cpy(Y1, dydt_in, dim)
    else:
        s = sys.function(t, y, Y1, sys.params)
        if s != 0:
            return s
    _cpy(y_onestep, y, dim)
    s = rk2imp_step(y_onestep, state, h, t, dim, sys)
    if s != 0:
        return s
    s = rk2imp_step(y, state, h / 2.0, t, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    _cpy(y0, y, dim)
    s = sys.function(t + h / 2.0, y, Y1, sys.params)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    s = rk2imp_step(y, state, h / 2.0, t + h / 2.0, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y0_orig, dim)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = 4.0 * (y_b[y_o + i] - y_onestep_b[y_onestep_o + i]) / 3.0
    return 0

def rk2imp_reset(vstate, dim):
    state = _ps(vstate, rk2imp_state_t)
    _fill(state.Y1, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    _fill(state.y_onestep, dim, 0.0)
    _fill(state.y0_orig, dim, 0.0)
    return 0

def rk2imp_order(vstate):
    state = _ps(vstate, rk2imp_state_t)
    state = None
    return 2

def rk2imp_free(vstate):
    state = _ps(vstate, rk2imp_state_t)
rk2imp_type = gsl_odeiv_step_type('rk2imp', 1, 1, rk2imp_alloc, rk2imp_apply, rk2imp_reset, rk2imp_order, rk2imp_free)
gsl_odeiv_step_rk2imp = rk2imp_type
from .._err import gsl_error
