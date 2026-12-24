"""Translated from ode-initval2/control.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._types import gsl_odeiv2_control_struct

def gsl_odeiv2_control_alloc(T):
    c = gsl_odeiv2_control_struct()
    if c is None:
        gsl_error('failed to allocate space for control struct', 8)
        return None
    c.type_ = T
    c.state = c.type_.alloc()
    if c.state is None:
        gsl_error('failed to allocate space for control state', 8)
        return None
    return c

def gsl_odeiv2_control_init(c, eps_abs, eps_rel, a_y, a_dydt):
    return c.type_.init(c.state, eps_abs, eps_rel, a_y, a_dydt)

def gsl_odeiv2_control_free(c):
    if not c is not None:
        return
    c.type_.free(c.state)

def gsl_odeiv2_control_name(c):
    return c.type_.name

def gsl_odeiv2_control_hadjust(c, s, y, yerr, dydt, h):
    return c.type_.hadjust(c.state, s.dimension, s.type_.order(s.state), y, yerr, dydt, h)

def gsl_odeiv2_control_errlevel(c, y, dydt, h, ind, errlev):
    return c.type_.errlevel(c.state, y, dydt, h, ind, errlev)

def gsl_odeiv2_control_set_driver(c, d):
    if d is not None:
        c.type_.set_driver(c.state, d)
    else:
        gsl_error('driver pointer is null', 3)
        return 3
    return 0
from .._err import gsl_error
