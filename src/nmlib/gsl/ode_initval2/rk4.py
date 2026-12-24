"""Translated from ode-initval2/rk4.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv2_step_type

class rk4_state_t(_Struct):
    __slots__ = ('k', 'k1', 'y0', 'ytmp', 'y_onestep')

    def __init__(self, k=None, k1=None, y0=None, ytmp=None, y_onestep=None):
        self.k = k
        self.k1 = k1
        self.y0 = y0
        self.ytmp = ytmp
        self.y_onestep = y_onestep

    def copy(self):
        return rk4_state_t(self.k, self.k1, self.y0, self.ytmp, self.y_onestep)

def stepper_set_driver_null(vstate, d):
    return 0

def rk4_alloc(dim):
    state = rk4_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk4_state', 8)
        return None
    state.k = ([0.0] * dim, 0)
    if state.k is None:
        gsl_error('failed to allocate space for k', 8)
        return None
    state.k1 = ([0.0] * dim, 0)
    if state.k1 is None:
        gsl_error('failed to allocate space for k1', 8)
        return None
    state.y0 = ([0.0] * dim, 0)
    if state.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    state.y_onestep = ([0.0] * dim, 0)
    if state.y_onestep is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    return state

def rk4_step(y, state, h, t, dim, sys):
    y_b, y_o = y or _N
    y0 = state.y0
    y0_b, y0_o = y0 or _N
    ytmp = state.ytmp
    ytmp_b, ytmp_o = ytmp or _N
    k = state.k
    k_b, k_o = k or _N
    for i in range(dim):
        y_b[y_o + i] += h / 6.0 * k_b[k_o + i]
        ytmp_b[ytmp_o + i] = y0_b[y0_o + i] + 0.5 * h * k_b[k_o + i]
    s = sys.function(t + 0.5 * h, ytmp, k, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        y_b[y_o + i] += h / 3.0 * k_b[k_o + i]
        ytmp_b[ytmp_o + i] = y0_b[y0_o + i] + 0.5 * h * k_b[k_o + i]
    s = sys.function(t + 0.5 * h, ytmp, k, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        y_b[y_o + i] += h / 3.0 * k_b[k_o + i]
        ytmp_b[ytmp_o + i] = y0_b[y0_o + i] + h * k_b[k_o + i]
    s = sys.function(t + h, ytmp, k, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        y_b[y_o + i] += h / 6.0 * k_b[k_o + i]
    return 0

def rk4_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rk4_state_t)
    k = state.k
    k1 = state.k1
    y0 = state.y0
    y_onestep = state.y_onestep
    y_onestep_b, y_onestep_o = y_onestep or _N
    _cpy(y0, y, dim)
    if dydt_in is not None:
        _cpy(k, dydt_in, dim)
    else:
        s = sys.function(t, y0, k, sys.params)
        if s != 0:
            return s
    _cpy(k1, k, dim)
    _cpy(y_onestep, y, dim)
    s = rk4_step(y_onestep, state, h, t, dim, sys)
    if s != 0:
        return s
    _cpy(k, k1, dim)
    s = rk4_step(y, state, h / 2.0, t, dim, sys)
    if s != 0:
        _cpy(y, y0, dim)
        return s
    s = sys.function(t + h / 2.0, y, k, sys.params)
    if s != 0:
        _cpy(y, y0, dim)
        return s
    _cpy(k1, y0, dim)
    _cpy(y0, y, dim)
    s = rk4_step(y, state, h / 2.0, t + h / 2.0, dim, sys)
    if s != 0:
        _cpy(y, k1, dim)
        return s
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, k1, dim)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = 4.0 * (y_b[y_o + i] - y_onestep_b[y_onestep_o + i]) / 15.0
    return 0

def rk4_reset(vstate, dim):
    state = _ps(vstate, rk4_state_t)
    _fill(state.k, dim, 0.0)
    _fill(state.k1, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    _fill(state.y_onestep, dim, 0.0)
    return 0

def rk4_order(vstate):
    state = _ps(vstate, rk4_state_t)
    state = None
    return 4

def rk4_free(vstate):
    state = _ps(vstate, rk4_state_t)
rk4_type = gsl_odeiv2_step_type('rk4', 1, 1, rk4_alloc, rk4_apply, stepper_set_driver_null, rk4_reset, rk4_order, rk4_free)
gsl_odeiv2_step_rk4 = rk4_type
from .._err import gsl_error
