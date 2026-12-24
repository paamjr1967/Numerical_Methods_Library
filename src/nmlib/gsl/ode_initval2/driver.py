"""Translated from ode-initval2/driver.c of the GNU Scientific Library 2.9.
Copyright (C) 2009, 2010 Tuomo Keskitalo
GNU General Public License, version 3 or later.
"""
from .._rt import _Field
from .._types import gsl_odeiv2_driver_struct

def driver_alloc(sys, hstart, T):
    if sys is None:
        gsl_error('gsl_odeiv2_system must be defined', 4)
        return None
    state = gsl_odeiv2_driver_struct()
    if state is None:
        gsl_error('failed to allocate space for driver state', 8)
        return None
    dim = sys.dimension
    if dim == 0:
        gsl_odeiv2_driver_free(state)
        gsl_error('gsl_odeiv2_system dimension must be a positive integer', 4)
        return None
    state.sys = sys
    state.s = gsl_odeiv2_step_alloc(T, dim)
    if state.s is None:
        gsl_odeiv2_driver_free(state)
        gsl_error('failed to allocate step object', 8)
        return None
    state.e = gsl_odeiv2_evolve_alloc(dim)
    if state.e is None:
        gsl_odeiv2_driver_free(state)
        gsl_error('failed to allocate evolve object', 8)
        return None
    if hstart > 0.0 or hstart < 0.0:
        state.h = hstart
    else:
        gsl_odeiv2_driver_free(state)
        gsl_error('invalid hstart', 4)
        return None
    state.h = hstart
    state.hmin = 0.0
    state.hmax = 1.7976931348623157e+308
    state.nmax = 0
    state.n = 0
    state.c = None
    return state

def gsl_odeiv2_driver_set_hmin(d, hmin):
    if abs(hmin) > abs(d.h) or abs(hmin) > d.hmax:
        gsl_error('hmin <= fabs(h) <= hmax required', 4)
        return 4
    d.hmin = abs(hmin)
    return 0

def gsl_odeiv2_driver_set_hmax(d, hmax):
    if abs(hmax) < abs(d.h) or abs(hmax) < d.hmin:
        gsl_error('hmin <= fabs(h) <= hmax required', 4)
        return 4
    if hmax > 0.0 or hmax < 0.0:
        d.hmax = abs(hmax)
    else:
        gsl_error('invalid hmax', 4)
        return 4
    return 0

def gsl_odeiv2_driver_set_nmax(d, nmax):
    d.nmax = nmax
    return 0

def gsl_odeiv2_driver_alloc_y_new(sys, T, hstart, epsabs, epsrel):
    state = driver_alloc(sys, hstart, T)
    if state is None:
        gsl_error('failed to allocate driver object', 8)
        return None
    if epsabs >= 0.0 and epsrel >= 0.0:
        state.c = gsl_odeiv2_control_y_new(epsabs, epsrel)
        if state.c is None:
            gsl_odeiv2_driver_free(state)
            gsl_error('failed to allocate control object', 8)
            return None
    else:
        gsl_odeiv2_driver_free(state)
        gsl_error('epsabs and epsrel must be positive', 4)
        return None
    gsl_odeiv2_step_set_driver(state.s, state)
    gsl_odeiv2_evolve_set_driver(state.e, state)
    gsl_odeiv2_control_set_driver(state.c, state)
    return state

def gsl_odeiv2_driver_alloc_yp_new(sys, T, hstart, epsabs, epsrel):
    state = driver_alloc(sys, hstart, T)
    if state is None:
        gsl_error('failed to allocate driver object', 8)
        return None
    if epsabs >= 0.0 and epsrel >= 0.0:
        state.c = gsl_odeiv2_control_yp_new(epsabs, epsrel)
        if state.c is None:
            gsl_odeiv2_driver_free(state)
            gsl_error('failed to allocate control object', 8)
            return None
    else:
        gsl_odeiv2_driver_free(state)
        gsl_error('epsabs and epsrel must be positive', 4)
        return None
    gsl_odeiv2_step_set_driver(state.s, state)
    gsl_odeiv2_evolve_set_driver(state.e, state)
    gsl_odeiv2_control_set_driver(state.c, state)
    return state

def gsl_odeiv2_driver_alloc_standard_new(sys, T, hstart, epsabs, epsrel, a_y, a_dydt):
    state = driver_alloc(sys, hstart, T)
    if state is None:
        gsl_error('failed to allocate driver object', 8)
        return None
    if epsabs >= 0.0 and epsrel >= 0.0:
        state.c = gsl_odeiv2_control_standard_new(epsabs, epsrel, a_y, a_dydt)
        if state.c is None:
            gsl_odeiv2_driver_free(state)
            gsl_error('failed to allocate control object', 8)
            return None
    else:
        gsl_odeiv2_driver_free(state)
        gsl_error('epsabs and epsrel must be positive', 4)
        return None
    gsl_odeiv2_step_set_driver(state.s, state)
    gsl_odeiv2_evolve_set_driver(state.e, state)
    gsl_odeiv2_control_set_driver(state.c, state)
    return state

def gsl_odeiv2_driver_alloc_scaled_new(sys, T, hstart, epsabs, epsrel, a_y, a_dydt, scale_abs):
    state = driver_alloc(sys, hstart, T)
    if state is None:
        gsl_error('failed to allocate driver object', 8)
        return None
    if epsabs >= 0.0 and epsrel >= 0.0:
        state.c = gsl_odeiv2_control_scaled_new(epsabs, epsrel, a_y, a_dydt, scale_abs, sys.dimension)
        if state.c is None:
            gsl_odeiv2_driver_free(state)
            gsl_error('failed to allocate control object', 8)
            return None
    else:
        gsl_odeiv2_driver_free(state)
        gsl_error('epsabs and epsrel must be positive', 4)
        return None
    gsl_odeiv2_step_set_driver(state.s, state)
    gsl_odeiv2_evolve_set_driver(state.e, state)
    gsl_odeiv2_control_set_driver(state.c, state)
    return state

def gsl_odeiv2_driver_apply(d, t, t1, y):
    sign = 0
    d.n = 0
    if d.h > 0.0:
        sign = 1
    else:
        sign = -1
    if sign * (t1 - t[0][t[1]]) < 0.0:
        gsl_error('integration limits and/or step direction not consistent', 4)
        return 4
    while sign * (t1 - t[0][t[1]]) > 0.0:
        s = gsl_odeiv2_evolve_apply(d.e, d.c, d.s, d.sys, t, t1, (_Field(d, 'h'), 0), y)
        if s != 0:
            return s
        if d.nmax > 0 and d.n > d.nmax:
            return 11
        if abs(d.h) > d.hmax:
            d.h = sign * d.hmax
        if abs(d.h) < d.hmin:
            return 27
        d.n = d.n + 1 & 18446744073709551615
    return 0

def gsl_odeiv2_driver_apply_fixed_step(d, t, h, n, y):
    d.n = 0
    for i in range(n):
        s = gsl_odeiv2_evolve_apply_fixed_step(d.e, d.c, d.s, d.sys, t, h, y)
        if s != 0:
            return s
        d.n = d.n + 1 & 18446744073709551615
    return 0

def gsl_odeiv2_driver_reset(d):
    s = gsl_odeiv2_evolve_reset(d.e)
    if s != 0:
        return s
    s = gsl_odeiv2_step_reset(d.s)
    if s != 0:
        return s
    return 0

def gsl_odeiv2_driver_reset_hstart(d, hstart):
    gsl_odeiv2_driver_reset(d)
    if d.hmin > abs(hstart) or abs(hstart) > d.hmax:
        gsl_error('hmin <= fabs(h) <= hmax required', 4)
        return 4
    if hstart > 0.0 or hstart < 0.0:
        d.h = hstart
    else:
        gsl_error('invalid hstart', 4)
        return 4
    return 0

def gsl_odeiv2_driver_free(state):
    if state.c is not None:
        gsl_odeiv2_control_free(state.c)
    if state.e is not None:
        gsl_odeiv2_evolve_free(state.e)
    if state.s is not None:
        gsl_odeiv2_step_free(state.s)
from .._err import gsl_error
from ..ode_initval2.control import gsl_odeiv2_control_free, gsl_odeiv2_control_set_driver
from ..ode_initval2.cscal import gsl_odeiv2_control_scaled_new
from ..ode_initval2.cstd import gsl_odeiv2_control_standard_new, gsl_odeiv2_control_y_new, gsl_odeiv2_control_yp_new
from ..ode_initval2.evolve import gsl_odeiv2_evolve_alloc, gsl_odeiv2_evolve_apply, gsl_odeiv2_evolve_apply_fixed_step, gsl_odeiv2_evolve_free, gsl_odeiv2_evolve_reset, gsl_odeiv2_evolve_set_driver
from ..ode_initval2.step import gsl_odeiv2_step_alloc, gsl_odeiv2_step_free, gsl_odeiv2_step_reset, gsl_odeiv2_step_set_driver
