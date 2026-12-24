"""Translated from ode-initval2/cscal.c of the GNU Scientific Library 2.9.
Copyright (C) 2002, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fdiv, _pow, _ps
from .._types import gsl_odeiv2_control_type

class sc_control_state_t(_Struct):
    __slots__ = ('eps_abs', 'eps_rel', 'a_y', 'a_dydt', 'scale_abs')

    def __init__(self, eps_abs=0.0, eps_rel=0.0, a_y=0.0, a_dydt=0.0, scale_abs=None):
        self.eps_abs = eps_abs
        self.eps_rel = eps_rel
        self.a_y = a_y
        self.a_dydt = a_dydt
        self.scale_abs = scale_abs

    def copy(self):
        return sc_control_state_t(self.eps_abs, self.eps_rel, self.a_y, self.a_dydt, self.scale_abs)

def control_set_driver_null(vstate, d):
    return 0

def sc_control_alloc():
    s = sc_control_state_t()
    if s is None:
        gsl_error('failed to allocate space for sc_control_state', 8)
        return None
    return s

def sc_control_init(vstate, eps_abs, eps_rel, a_y, a_dydt):
    s = _ps(vstate, sc_control_state_t)
    if eps_abs < 0.0:
        gsl_error('eps_abs is negative', 4)
        return 4
    elif eps_rel < 0.0:
        gsl_error('eps_rel is negative', 4)
        return 4
    elif a_y < 0.0:
        gsl_error('a_y is negative', 4)
        return 4
    elif a_dydt < 0.0:
        gsl_error('a_dydt is negative', 4)
        return 4
    s.eps_rel = eps_rel
    s.eps_abs = eps_abs
    s.a_y = a_y
    s.a_dydt = a_dydt
    return 0

def sc_control_hadjust(vstate, dim, ord, y, yerr, yp, h):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    yp_b, yp_o = yp or _N
    state = _ps(vstate, sc_control_state_t)
    eps_abs = state.eps_abs
    eps_rel = state.eps_rel
    a_y = state.a_y
    a_dydt = state.a_dydt
    scale_abs = state.scale_abs
    scale_abs_b, scale_abs_o = scale_abs or _N
    S = 0.9
    h_old = h[0][h[1]]
    rmax = 2.2250738585072014e-308
    for i in range(dim):
        D0 = eps_rel * (a_y * abs(y_b[y_o + i]) + a_dydt * abs(h_old * yp_b[yp_o + i])) + eps_abs * scale_abs_b[scale_abs_o + i]
        r = _fdiv(abs(yerr_b[yerr_o + i]), abs(D0))
        rmax = r if r > rmax else rmax
    if rmax > 1.1:
        r = _fdiv(S, _pow(rmax, 1.0 / ord if ord else _fdiv(1.0, ord)))
        if r < 0.2:
            r = 0.2
        h[0][h[1]] = r * h_old
        return -1
    elif rmax < 0.5:
        r = _fdiv(S, _pow(rmax, _fdiv(1.0, ord + 1.0)))
        maxscale = 4.9
        if r > maxscale:
            r = maxscale
        if r < 1.0:
            r = 1.0
        h[0][h[1]] = r * h_old
        return 1
    else:
        return 0

def sc_control_errlevel(vstate, y, dydt, h, ind, errlev):
    state = _ps(vstate, sc_control_state_t)
    eps_abs = state.eps_abs
    eps_rel = state.eps_rel
    a_y = state.a_y
    a_dydt = state.a_dydt
    scale_abs = state.scale_abs
    errlev[0][errlev[1]] = eps_rel * (a_y * abs(y) + a_dydt * abs(h * dydt)) + eps_abs * scale_abs[0][scale_abs[1] + ind]
    if errlev[0][errlev[1]] <= 0.0:
        gsl_error('errlev <= zero', 7)
        return 7
    return 0

def sc_control_free(vstate):
    state = _ps(vstate, sc_control_state_t)

def gsl_odeiv2_control_scaled_new(eps_abs, eps_rel, a_y, a_dydt, scale_abs, dim):
    c = gsl_odeiv2_control_alloc(gsl_odeiv2_control_scaled)
    status = gsl_odeiv2_control_init(c, eps_abs, eps_rel, a_y, a_dydt)
    if status != 0:
        gsl_odeiv2_control_free(c)
        gsl_error('error trying to initialize control', status)
        return None
    s = _ps(c.state, sc_control_state_t)
    s.scale_abs = ([0.0] * dim, 0)
    if s.scale_abs is None:
        gsl_error('failed to allocate space for scale_abs', 8)
        return None
    _cpy(s.scale_abs, scale_abs, dim)
    return c
sc_control_type = gsl_odeiv2_control_type('scaled', sc_control_alloc, sc_control_init, sc_control_hadjust, sc_control_errlevel, control_set_driver_null, sc_control_free)
gsl_odeiv2_control_scaled = sc_control_type
from .._err import gsl_error
from ..ode_initval2.control import gsl_odeiv2_control_alloc, gsl_odeiv2_control_free, gsl_odeiv2_control_init
