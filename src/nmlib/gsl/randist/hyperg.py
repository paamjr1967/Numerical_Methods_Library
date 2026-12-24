"""Translated from randist/hyperg.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp

def gsl_ran_hypergeometric(r, n1, n2, t):
    n = n1 + n2 & 4294967295
    i = 0
    a = n1
    b = n1 + n2 & 4294967295
    k = 0
    if t > n:
        t = n
    if t < n // 2:
        for i in range(t):
            u = gsl_rng_uniform(r)
            if b * u < a:
                k = k + 1 & 4294967295
                if k == n1:
                    return k
                a = a - 1 & 4294967295
            b = b - 1 & 4294967295
        return k
    else:
        for i in range(n - t & 4294967295):
            u = gsl_rng_uniform(r)
            if b * u < a:
                k = k + 1 & 4294967295
                if k == n1:
                    return n1 - k & 4294967295
                a = a - 1 & 4294967295
            b = b - 1 & 4294967295
        return n1 - k & 4294967295

def gsl_ran_hypergeometric_pdf(k, n1, n2, t):
    if t > n1 + n2 & 4294967295:
        t = n1 + n2 & 4294967295
    if k > n1 or k > t:
        return 0.0
    elif t > n2 and k + n2 & 4294967295 < t:
        return 0.0
    else:
        c1 = gsl_sf_lnchoose(n1, k)
        c2 = gsl_sf_lnchoose(n2, t - k & 4294967295)
        c3 = gsl_sf_lnchoose(n1 + n2 & 4294967295, t)
        p = _exp(c1 + c2 - c3)
        return p
from ..rng.inline import gsl_rng_uniform
from ..specfunc.gamma import gsl_sf_lnchoose
