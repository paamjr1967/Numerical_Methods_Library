"""Translated from ode-initval2/rk2.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv2_step_type

class rk2_state_t(_Struct):
    __slots__ = ('k1', 'k2', 'k3', 'ytmp')

    def __init__(self, k1=None, k2=None, k3=None, ytmp=None):
        self.k1 = k1
        self.k2 = k2
        self.k3 = k3
        self.ytmp = ytmp

    def copy(self):
        return rk2_state_t(self.k1, self.k2, self.k3, self.ytmp)

def stepper_set_driver_null(vstate, d):
    return 0

def rk2_alloc(dim):
    state = rk2_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk2_state', 8)
        return None
    state.k1 = ([0.0] * dim, 0)
    if state.k1 is None:
        gsl_error('failed to allocate space for k1', 8)
        return None
    state.k2 = ([0.0] * dim, 0)
    if state.k2 is None:
        gsl_error('failed to allocate space for k2', 8)
        return None
    state.k3 = ([0.0] * dim, 0)
    if state.k3 is None:
        gsl_error('failed to allocate space for k3', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    return state

def rk2_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rk2_state_t)
    k1 = state.k1
    k1_b, k1_o = k1 or _N
    k2 = state.k2
    k2_b, k2_o = k2 or _N
    k3 = state.k3
    k3_b, k3_o = k3 or _N
    ytmp = state.ytmp
    ytmp_b, ytmp_o = ytmp or _N
    if dydt_in is not None:
        _cpy(k1, dydt_in, dim)
    else:
        s = sys.function(t, y, k1, sys.params)
        if s != 0:
            return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + 0.5 * h * k1_b[k1_o + i]
    s = sys.function(t + 0.5 * h, ytmp, k2, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (-k1_b[k1_o + i] + 2.0 * k2_b[k2_o + i])
    s = sys.function(t + h, ytmp, k3, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i]
        ksum3 = (k1_b[k1_o + i] + 4.0 * k2_b[k2_o + i] + k3_b[k3_o + i]) / 6.0
        y_b[y_o + i] += h * ksum3
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, ytmp, dim)
            return s
    for i in range(dim):
        ksum3 = (k1_b[k1_o + i] + 4.0 * k2_b[k2_o + i] + k3_b[k3_o + i]) / 6.0
        yerr_b[yerr_o + i] = h * (k2_b[k2_o + i] - ksum3)
    return 0

def rk2_reset(vstate, dim):
    state = _ps(vstate, rk2_state_t)
    _fill(state.k1, dim, 0.0)
    _fill(state.k2, dim, 0.0)
    _fill(state.k3, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    return 0

def rk2_order(vstate):
    state = _ps(vstate, rk2_state_t)
    state = None
    return 2

def rk2_free(vstate):
    state = _ps(vstate, rk2_state_t)
rk2_type = gsl_odeiv2_step_type('rk2', 1, 1, rk2_alloc, rk2_apply, stepper_set_driver_null, rk2_reset, rk2_order, rk2_free)
gsl_odeiv2_step_rk2 = rk2_type
from .._err import gsl_error
