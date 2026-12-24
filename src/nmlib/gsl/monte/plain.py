"""Translated from monte/plain.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2009 Michael Booth
Author: MJB
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _inf, _sqrt
from .._types import gsl_monte_plain_state

def gsl_monte_plain_integrate(f, xl, xu, dim, calls, r, state, result, abserr):
    xl_b, xl_o = xl or _N
    xu_b, xu_o = xu or _N
    m = 0.0
    q = 0.0
    x = state.x
    x_b, x_o = x or _N
    if dim != state.dim:
        gsl_error('number of dimensions must match allocated size', 4)
        return 4
    for i in range(dim):
        if xu_b[xu_o + i] <= xl_b[xl_o + i]:
            gsl_error('xu must be greater than xl', 4)
            return 4
        if xu_b[xu_o + i] - xl_b[xl_o + i] > 1.7976931348623157e+308:
            gsl_error('Range of integration is too large, please rescale', 4)
            return 4
    vol = 1.0
    for i in range(dim):
        vol *= xu_b[xu_o + i] - xl_b[xl_o + i]
    for n in range(calls):
        for i in range(dim):
            x_b[x_o + i] = xl_b[xl_o + i] + gsl_rng_uniform_pos(r) * (xu_b[xu_o + i] - xl_b[xl_o + i])
        fval = f.f(x, f.dim, f.params)
        d = fval - m
        m += _fdiv(d, n + 1.0)
        q += d * d * _fdiv(n, n + 1.0)
    result[0][result[1]] = vol * m
    if calls < 2:
        abserr[0][abserr[1]] = _inf
    else:
        abserr[0][abserr[1]] = vol * _sqrt(_fdiv(q, calls * (calls - 1.0)))
    return 0

def gsl_monte_plain_alloc(dim):
    s = gsl_monte_plain_state()
    if s is None:
        gsl_error('failed to allocate space for state struct', 8)
        return None
    s.x = ([0.0] * dim, 0)
    if s.x is None:
        gsl_error('failed to allocate space for working vector', 8)
        return None
    s.dim = dim
    return s

def gsl_monte_plain_init(s):
    for i in range(s.dim):
        s.x[0][s.x[1] + i] = 0.0
    return 0

def gsl_monte_plain_free(s):
    if not s is not None:
        return
from .._err import gsl_error
from ..rng.inline import gsl_rng_uniform_pos
