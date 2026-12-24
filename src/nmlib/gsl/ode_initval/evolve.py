"""Translated from ode-initval/evolve.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _cpy
from .._types import gsl_odeiv_evolve

def gsl_odeiv_evolve_alloc(dim):
    e = gsl_odeiv_evolve()
    if e is None:
        gsl_error('failed to allocate space for evolve struct', 8)
        return None
    e.y0 = ([0.0] * dim, 0)
    if e.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    e.yerr = ([0.0] * dim, 0)
    if e.yerr is None:
        gsl_error('failed to allocate space for yerr', 8)
        return None
    e.dydt_in = ([0.0] * dim, 0)
    if e.dydt_in is None:
        gsl_error('failed to allocate space for dydt_in', 8)
        return None
    e.dydt_out = ([0.0] * dim, 0)
    if e.dydt_out is None:
        gsl_error('failed to allocate space for dydt_out', 8)
        return None
    e.dimension = dim
    e.count = 0
    e.failed_steps = 0
    e.last_step = 0.0
    return e

def gsl_odeiv_evolve_reset(e):
    e.count = 0
    e.failed_steps = 0
    e.last_step = 0.0
    return 0

def gsl_odeiv_evolve_free(e):
    if not e is not None:
        return

class _Goto_try_step(Exception):
    pass

def gsl_odeiv_evolve_apply(e, con, step, dydt, t, t1, h, y):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                t0 = t[0][t[1]]
                h0 = [h[0][h[1]]]
                final_step = 0
                dt = t1 - t0
                if e.dimension != step.dimension:
                    gsl_error('step dimension must match evolution size', 4)
                    return 4
                if dt < 0.0 and h0[0] > 0.0 or (dt > 0.0 and h0[0] < 0.0):
                    gsl_error('step direction must match interval direction', 4)
                    return 4
                if con is not None:
                    _cpy(e.y0, y, e.dimension)
                if step.type_.can_use_dydt_in:
                    status = dydt.function(t0, y, e.dydt_in, dydt.params)
                    if status:
                        return status
            if _pc1 <= 1:
                if dt >= 0.0 and h0[0] > dt or (dt < 0.0 and h0[0] < dt):
                    h0[0] = dt
                    final_step = 1
                else:
                    final_step = 0
                if step.type_.can_use_dydt_in:
                    step_status = gsl_odeiv_step_apply(step, t0, h0[0], y, e.yerr, e.dydt_in, e.dydt_out, dydt)
                else:
                    step_status = gsl_odeiv_step_apply(step, t0, h0[0], y, e.yerr, None, e.dydt_out, dydt)
                if step_status != 0:
                    h[0][h[1]] = h0[0]
                    t[0][t[1]] = t0
                    return step_status
                e.count = e.count + 1 & 18446744073709551615
                e.last_step = h0[0]
                if final_step:
                    t[0][t[1]] = t1
                else:
                    t[0][t[1]] = t0 + h0[0]
                if con is not None:
                    h_old = h0[0]
                    hadjust_status = gsl_odeiv_control_hadjust(con, step, y, e.yerr, e.dydt_out, (h0, 0))
                    if hadjust_status == -1:
                        t_curr = t[0][t[1]]
                        t_next = t[0][t[1]] + h0[0]
                        if abs(h0[0]) < abs(h_old) and t_next != t_curr:
                            _cpy(y, e.y0, dydt.dimension)
                            e.failed_steps = e.failed_steps + 1 & 18446744073709551615
                            raise _Goto_try_step
                        else:
                            h0[0] = h_old
                h[0][h[1]] = h0[0]
                return step_status
            break
        except _Goto_try_step:
            _pc1 = 1
from .._err import gsl_error
from ..ode_initval.control import gsl_odeiv_control_hadjust
from ..ode_initval.step import gsl_odeiv_step_apply
