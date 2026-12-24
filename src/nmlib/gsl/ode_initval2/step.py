"""Translated from ode-initval2/step.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._types import gsl_odeiv2_step_struct

def gsl_odeiv2_step_alloc(T, dim):
    s = gsl_odeiv2_step_struct()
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

def gsl_odeiv2_step_name(s):
    return s.type_.name

def gsl_odeiv2_step_order(s):
    return s.type_.order(s.state)

def gsl_odeiv2_step_apply(s, t, h, y, yerr, dydt_in, dydt_out, dydt):
    return s.type_.apply(s.state, s.dimension, t, h, y, yerr, dydt_in, dydt_out, dydt)

def gsl_odeiv2_step_reset(s):
    return s.type_.reset(s.state, s.dimension)

def gsl_odeiv2_step_free(s):
    if not s is not None:
        return
    s.type_.free(s.state)

def gsl_odeiv2_step_set_driver(s, d):
    if d is not None:
        s.type_.set_driver(s.state, d)
    else:
        gsl_error('driver pointer is null', 3)
        return 3
    return 0
from .._err import gsl_error
