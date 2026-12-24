"""Translated from ode-initval/rk4imp.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv_step_type

class rk4imp_state_t(_Struct):
    __slots__ = ('k1nu', 'k2nu', 'ytmp1', 'ytmp2', 'y0', 'y0_orig', 'y_onestep')

    def __init__(self, k1nu=None, k2nu=None, ytmp1=None, ytmp2=None, y0=None, y0_orig=None, y_onestep=None):
        self.k1nu = k1nu
        self.k2nu = k2nu
        self.ytmp1 = ytmp1
        self.ytmp2 = ytmp2
        self.y0 = y0
        self.y0_orig = y0_orig
        self.y_onestep = y_onestep

    def copy(self):
        return rk4imp_state_t(self.k1nu, self.k2nu, self.ytmp1, self.ytmp2, self.y0, self.y0_orig, self.y_onestep)

def rk4imp_alloc(dim):
    state = rk4imp_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk4imp_state', 8)
        return None
    state.k1nu = ([0.0] * dim, 0)
    if state.k1nu is None:
        gsl_error('failed to allocate space for k1nu', 8)
        return None
    state.k2nu = ([0.0] * dim, 0)
    if state.k2nu is None:
        gsl_error('failed to allocate space for k2nu', 8)
        return None
    state.ytmp1 = ([0.0] * dim, 0)
    if state.ytmp1 is None:
        gsl_error('failed to allocate space for ytmp1', 8)
        return None
    state.ytmp2 = ([0.0] * dim, 0)
    if state.ytmp2 is None:
        gsl_error('failed to allocate space for ytmp2', 8)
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

def rk4imp_step(y, state, h, t, dim, sys):
    y_b, y_o = y or _N
    ir3 = 0.5773502691896258
    iter_steps = 3
    k1nu = state.k1nu
    k1nu_b, k1nu_o = k1nu or _N
    k2nu = state.k2nu
    k2nu_b, k2nu_o = k2nu or _N
    ytmp1 = state.ytmp1
    ytmp1_b, ytmp1_o = ytmp1 or _N
    ytmp2 = state.ytmp2
    ytmp2_b, ytmp2_o = ytmp2 or _N
    for nu in range(iter_steps):
        for i in range(dim):
            ytmp1_b[ytmp1_o + i] = y_b[y_o + i] + h * (0.25 * k1nu_b[k1nu_o + i] + 0.5 * (0.5 - ir3) * k2nu_b[k2nu_o + i])
            ytmp2_b[ytmp2_o + i] = y_b[y_o + i] + h * (0.25 * k2nu_b[k2nu_o + i] + 0.5 * (0.5 + ir3) * k1nu_b[k1nu_o + i])
        s = sys.function(t + 0.5 * h * (1.0 - ir3), ytmp1, k1nu, sys.params)
        if s != 0:
            return s
        s = sys.function(t + 0.5 * h * (1.0 + ir3), ytmp2, k2nu, sys.params)
        if s != 0:
            return s
    for i in range(dim):
        d_i = 0.5 * (k1nu_b[k1nu_o + i] + k2nu_b[k2nu_o + i])
        y_b[y_o + i] += h * d_i
    return 0

def rk4imp_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rk4imp_state_t)
    y0 = state.y0
    y0_orig = state.y0_orig
    y_onestep = state.y_onestep
    y_onestep_b, y_onestep_o = y_onestep or _N
    k1nu = state.k1nu
    k2nu = state.k2nu
    _cpy(y0, y, dim)
    _cpy(y0_orig, y, dim)
    if dydt_in is not None:
        _cpy(k1nu, dydt_in, dim)
    else:
        s = sys.function(t, y, k1nu, sys.params)
        if s != 0:
            return s
    _cpy(k2nu, k1nu, dim)
    _cpy(y_onestep, y, dim)
    s = rk4imp_step(y_onestep, state, h, t, dim, sys)
    if s != 0:
        return s
    s = rk4imp_step(y, state, h / 2.0, t, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    _cpy(y0, y, dim)
    s = sys.function(t + h / 2.0, y, k1nu, sys.params)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    _cpy(k2nu, k1nu, dim)
    s = rk4imp_step(y, state, h / 2.0, t + h / 2.0, dim, sys)
    if s != 0:
        _cpy(y, y0_orig, dim)
        return s
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y0_orig, dim)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = 4.0 * (y_b[y_o + i] - y_onestep_b[y_onestep_o + i]) / 15.0
    return 0

def rk4imp_reset(vstate, dim):
    state = _ps(vstate, rk4imp_state_t)
    _fill(state.y_onestep, dim, 0.0)
    _fill(state.y0_orig, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    _fill(state.k1nu, dim, 0.0)
    _fill(state.k2nu, dim, 0.0)
    _fill(state.ytmp1, dim, 0.0)
    _fill(state.ytmp2, dim, 0.0)
    return 0

def rk4imp_order(vstate):
    state = _ps(vstate, rk4imp_state_t)
    state = None
    return 4

def rk4imp_free(vstate):
    state = _ps(vstate, rk4imp_state_t)
rk4imp_type = gsl_odeiv_step_type('rk4imp', 1, 1, rk4imp_alloc, rk4imp_apply, rk4imp_reset, rk4imp_order, rk4imp_free)
gsl_odeiv_step_rk4imp = rk4imp_type
from .._err import gsl_error
