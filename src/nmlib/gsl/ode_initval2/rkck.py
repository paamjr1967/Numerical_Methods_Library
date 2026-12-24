"""Translated from ode-initval2/rkck.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv2_step_type

class rkck_state_t(_Struct):
    __slots__ = ('k1', 'k2', 'k3', 'k4', 'k5', 'k6', 'y0', 'ytmp')

    def __init__(self, k1=None, k2=None, k3=None, k4=None, k5=None, k6=None, y0=None, ytmp=None):
        self.k1 = k1
        self.k2 = k2
        self.k3 = k3
        self.k4 = k4
        self.k5 = k5
        self.k6 = k6
        self.y0 = y0
        self.ytmp = ytmp

    def copy(self):
        return rkck_state_t(self.k1, self.k2, self.k3, self.k4, self.k5, self.k6, self.y0, self.ytmp)
ah = [0.2, 0.3, 0.6, 1.0, 0.875]
b21 = 0.2
b3 = [0.075, 0.225]
b4 = [0.3, -0.9, 1.2]
b5 = [-0.2037037037037037, 2.5, -2.5925925925925926, 1.2962962962962963]
b6 = [0.029495804398148147, 0.341796875, 0.041594328703703706, 0.40034541377314814, 0.061767578125]
c1 = 0.09788359788359788
c3 = 0.4025764895330113
c4 = 0.21043771043771045
c6 = 0.2891022021456804
ec = [0.0, -0.004293774801587311, 0.0, 0.018668586093857853, -0.034155026830808066, -0.019321986607142856, 0.03910220214568039]

def stepper_set_driver_null(vstate, d):
    return 0

def rkck_alloc(dim):
    state = rkck_state_t()
    if state is None:
        gsl_error('failed to allocate space for rkck_state', 8)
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
    state.k4 = ([0.0] * dim, 0)
    if state.k4 is None:
        gsl_error('failed to allocate space for k4', 8)
        return None
    state.k5 = ([0.0] * dim, 0)
    if state.k5 is None:
        gsl_error('failed to allocate space for k5', 8)
        return None
    state.k6 = ([0.0] * dim, 0)
    if state.k6 is None:
        gsl_error('failed to allocate space for k6', 8)
        return None
    state.y0 = ([0.0] * dim, 0)
    if state.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    return state

def rkck_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rkck_state_t)
    k1 = state.k1
    k1_b, k1_o = k1 or _N
    k2 = state.k2
    k2_b, k2_o = k2 or _N
    k3 = state.k3
    k3_b, k3_o = k3 or _N
    k4 = state.k4
    k4_b, k4_o = k4 or _N
    k5 = state.k5
    k5_b, k5_o = k5 or _N
    k6 = state.k6
    k6_b, k6_o = k6 or _N
    ytmp = state.ytmp
    ytmp_b, ytmp_o = ytmp or _N
    y0 = state.y0
    _cpy(y0, y, dim)
    if dydt_in is not None:
        _cpy(k1, dydt_in, dim)
    else:
        s = sys.function(t, y, k1, sys.params)
        if s != 0:
            return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + b21 * h * k1_b[k1_o + i]
    s = sys.function(t + ah[0] * h, ytmp, k2, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b3[0] * k1_b[k1_o + i] + b3[1] * k2_b[k2_o + i])
    s = sys.function(t + ah[1] * h, ytmp, k3, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b4[0] * k1_b[k1_o + i] + b4[1] * k2_b[k2_o + i] + b4[2] * k3_b[k3_o + i])
    s = sys.function(t + ah[2] * h, ytmp, k4, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b5[0] * k1_b[k1_o + i] + b5[1] * k2_b[k2_o + i] + b5[2] * k3_b[k3_o + i] + b5[3] * k4_b[k4_o + i])
    s = sys.function(t + ah[3] * h, ytmp, k5, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b6[0] * k1_b[k1_o + i] + b6[1] * k2_b[k2_o + i] + b6[2] * k3_b[k3_o + i] + b6[3] * k4_b[k4_o + i] + b6[4] * k5_b[k5_o + i])
    s = sys.function(t + ah[4] * h, ytmp, k6, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        d_i = c1 * k1_b[k1_o + i] + c3 * k3_b[k3_o + i] + c4 * k4_b[k4_o + i] + c6 * k6_b[k6_o + i]
        y_b[y_o + i] += h * d_i
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y0, dim)
            return s
    for i in range(dim):
        yerr_b[yerr_o + i] = h * (ec[1] * k1_b[k1_o + i] + ec[3] * k3_b[k3_o + i] + ec[4] * k4_b[k4_o + i] + ec[5] * k5_b[k5_o + i] + ec[6] * k6_b[k6_o + i])
    return 0

def rkck_reset(vstate, dim):
    state = _ps(vstate, rkck_state_t)
    _fill(state.k1, dim, 0.0)
    _fill(state.k2, dim, 0.0)
    _fill(state.k3, dim, 0.0)
    _fill(state.k4, dim, 0.0)
    _fill(state.k5, dim, 0.0)
    _fill(state.k6, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    _fill(state.y0, dim, 0.0)
    return 0

def rkck_order(vstate):
    state = _ps(vstate, rkck_state_t)
    state = None
    return 5

def rkck_free(vstate):
    state = _ps(vstate, rkck_state_t)
rkck_type = gsl_odeiv2_step_type('rkck', 1, 1, rkck_alloc, rkck_apply, stepper_set_driver_null, rkck_reset, rkck_order, rkck_free)
gsl_odeiv2_step_rkck = rkck_type
from .._err import gsl_error
