"""Translated from randist/poisson.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _int, _log

def gsl_ran_poisson(r, mu):
    prod = 1.0
    k = 0
    while mu > 10.0:
        m = _int(mu * 0.875) & 4294967295
        X = gsl_ran_gamma_int(r, m)
        if X >= mu:
            return k + gsl_ran_binomial(r, mu / X if X else _fdiv(mu, X), m - 1 & 4294967295) & 4294967295
        else:
            k = k + m & 4294967295
            mu -= X
    emu = _exp(-mu)
    while True:
        prod *= gsl_rng_uniform(r)
        k = k + 1 & 4294967295
        if not prod > emu:
            break
    return k - 1 & 4294967295

def gsl_ran_poisson_array(r, n, array, mu):
    array_b, array_o = array or _N
    for i in range(n):
        array_b[array_o + i] = gsl_ran_poisson(r, mu)
    return

def gsl_ran_poisson_pdf(k, mu):
    if mu == 0.0:
        p = 1.0 if k == 0 else 0.0
    else:
        lf = gsl_sf_lnfact(k)
        p = _exp(_log(mu) * k - lf - mu)
    return p
from ..randist.binomial_tpe import gsl_ran_binomial
from ..randist.gamma import gsl_ran_gamma_int
from ..rng.inline import gsl_rng_uniform
from ..specfunc.gamma_.gamma import gsl_sf_lnfact
