"""Translated from randist/binomial.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log

def gsl_ran_binomial_knuth(r, p, n):
    k = 0
    while n > 10:
        a = 1 + n // 2 & 4294967295
        b = 1 + n - a & 4294967295
        X = gsl_ran_beta(r, float(a), float(b))
        if X >= p:
            n = a - 1 & 4294967295
            p = p / X if X else _fdiv(p, X)
        else:
            k = k + a & 4294967295
            n = b - 1 & 4294967295
            p = _fdiv(p - X, 1.0 - X)
    for i in range(n):
        u = gsl_rng_uniform(r)
        if u < p:
            k = k + 1 & 4294967295
    return k

def gsl_ran_binomial_pdf(k, p, n):
    if k > n:
        return 0.0
    else:
        if p == 0.0:
            P = float(1 if k == 0 else 0)
        elif p == 1.0:
            P = float(1 if k == n else 0)
        else:
            ln_Cnk = gsl_sf_lnchoose(n, k)
            P = ln_Cnk + k * _log(p) + (n - k & 4294967295) * gsl_sf_log1p(-p)
            P = _exp(P)
        return P
from ..randist.beta import gsl_ran_beta
from ..rng.inline import gsl_rng_uniform
from ..specfunc.gamma import gsl_sf_lnchoose
from ..specfunc.log_.log1p import gsl_sf_log1p
