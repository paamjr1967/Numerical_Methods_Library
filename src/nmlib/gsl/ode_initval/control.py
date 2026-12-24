"""Translated from ode-initval/control.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._types import gsl_odeiv_control

def gsl_odeiv_control_alloc(T):
    c = gsl_odeiv_control()
    if c is None:
        gsl_error('failed to allocate space for control struct', 8)
        return None
    c.type_ = T
    c.state = c.type_.alloc()
    if c.state is None:
        gsl_error('failed to allocate space for control state', 8)
        return None
    return c

def gsl_odeiv_control_init(c, eps_abs, eps_rel, a_y, a_dydt):
    return c.type_.init(c.state, eps_abs, eps_rel, a_y, a_dydt)

def gsl_odeiv_control_free(c):
    if not c is not None:
        return
    c.type_.free(c.state)

def gsl_odeiv_control_name(c):
    return c.type_.name

def gsl_odeiv_control_hadjust(c, s, y, yerr, dydt, h):
    return c.type_.hadjust(c.state, s.dimension, s.type_.order(s.state), y, yerr, dydt, h)
from .._err import gsl_error
