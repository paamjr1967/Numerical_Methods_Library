"""Translated from ode-initval/gear2.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv_step_type

class gear2_state_t(_Struct):
    __slots__ = ('primed', 't_primed', 'last_h', 'primer', 'yim1', 'k', 'y0', 'y0_orig', 'y_onestep', 'stutter')

    def __init__(self, primed=0, t_primed=0.0, last_h=0.0, primer=None, yim1=None, k=None, y0=None, y0_orig=None, y_onestep=None, stutter=0):
        self.primed = primed
        self.t_primed = t_primed
        self.last_h = last_h
        self.primer = primer
        self.yim1 = yim1
        self.k = k
        self.y0 = y0
        self.y0_orig = y0_orig
        self.y_onestep = y_onestep
        self.stutter = stutter

    def copy(self):
        return gear2_state_t(self.primed, self.t_primed, self.last_h, self.primer, self.yim1, self.k, self.y0, self.y0_orig, self.y_onestep, self.stutter)

def gear2_alloc(dim):
    state = gear2_state_t()
    if state is None:
        gsl_error('failed to allocate space for gear2_state', 8)
        return None
    state.yim1 = ([0.0] * dim, 0)
    if state.yim1 is None:
        gsl_error('failed to allocate space for yim1', 8)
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
        gsl_error('failed to allocate space for y0_orig', 8)
        return None
    state.primed = 0
    state.primer = gsl_odeiv_step_alloc(gsl_odeiv_step_rk4imp, dim)
    if state.primer is None:
        gsl_error('failed to allocate space for primer', 8)
        return None
    state.last_h = 0.0
    return state

def gear2_step(y, state, h, t, dim, sys):
    y_b, y_o = y or _N
    iter_steps = 3
    y0 = state.y0
    y0_b, y0_o = y0 or _N
    yim1 = state.yim1
    yim1_b, yim1_o = yim1 or _N
    k = state.k
    k_b, k_o = k or _N
    for nu in range(iter_steps):
        s = sys.function(t + h, y, k, sys.params)
        if s != 0:
            return s
        for i in range(dim):
            y_b[y_o + i] = (4.0 * y0_b[y0_o + i] - yim1_b[yim1_o + i] + 2.0 * h * k_b[k_o + i]) / 3.0
    return 0

def gear2_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, gear2_state_t)
    state.stutter = 0
    if (state.primed == 0 or t == state.t_primed) or h != state.last_h:
        _cpy(state.yim1, y, dim)
        status = gsl_odeiv_step_apply(state.primer, t, h, y, yerr, dydt_in, dydt_out, sys)
        state.primed = 1
        state.t_primed = t
        state.last_h = h
        state.stutter = 1
        return status
    else:
        k = state.k
        y0 = state.y0
        y0_b, y0_o = y0 or _N
        y0_orig = state.y0_orig
        yim1 = state.yim1
        yim1_b, yim1_o = yim1 or _N
        y_onestep = state.y_onestep
        y_onestep_b, y_onestep_o = y_onestep or _N
        _cpy(y0, y, dim)
        _cpy(y0_orig, y, dim)
        if dydt_out is not None:
            _cpy(k, dydt_out, dim)
        _cpy(y_onestep, y, dim)
        s = gear2_step(y_onestep, state, h, t, dim, sys)
        if s != 0:
            return s
        s = gear2_step(y, state, h / 2.0, t, dim, sys)
        if s != 0:
            _cpy(y, y0_orig, dim)
            return s
        _cpy(y0, y, dim)
        s = gear2_step(y, state, h / 2.0, t + h / 2.0, dim, sys)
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
            yim1_b[yim1_o + i] = y0_b[y0_o + i]
        state.last_h = h
        return 0

def gear2_reset(vstate, dim):
    state = _ps(vstate, gear2_state_t)
    _fill(state.yim1, dim, 0.0)
    _fill(state.k, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    state.primed = 0
    state.last_h = 0.0
    return 0

def gear2_order(vstate):
    state = _ps(vstate, gear2_state_t)
    state = None
    return 3

def gear2_free(vstate):
    state = _ps(vstate, gear2_state_t)
    gsl_odeiv_step_free(state.primer)
gear2_type = gsl_odeiv_step_type('gear2', 1, 0, gear2_alloc, gear2_apply, gear2_reset, gear2_order, gear2_free)
gsl_odeiv_step_gear2 = gear2_type
from .._err import gsl_error
from ..ode_initval.step import gsl_odeiv_step_alloc, gsl_odeiv_step_apply, gsl_odeiv_step_free
from ..ode_initval.rk4imp import gsl_odeiv_step_rk4imp
