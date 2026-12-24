"""Translated from ode-initval/step.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._types import gsl_odeiv_step

def gsl_odeiv_step_alloc(T, dim):
    s = gsl_odeiv_step()
    if s is None:
        gsl_error('failed to allocate space for ode struct', 8)
        return None
    s.type_ = T
    s.dimension = dim
    s.state = s.type_.alloc(dim)
    if s.state is None:
        gsl_error('failed to allocate space for ode state', 8)
        return None
    return s

def gsl_odeiv_step_name(s):
    return s.type_.name

def gsl_odeiv_step_order(s):
    return s.type_.order(s.state)

def gsl_odeiv_step_apply(s, t, h, y, yerr, dydt_in, dydt_out, dydt):
    return s.type_.apply(s.state, s.dimension, t, h, y, yerr, dydt_in, dydt_out, dydt)

def gsl_odeiv_step_reset(s):
    return s.type_.reset(s.state, s.dimension)

def gsl_odeiv_step_free(s):
    if not s is not None:
        return
    s.type_.free(s.state)
from .._err import gsl_error
