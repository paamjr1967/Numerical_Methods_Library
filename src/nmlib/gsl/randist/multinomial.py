"""Translated from randist/multinomial.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Gavin E. Crooks <gec@compbio.berkeley.edu>
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _log

def gsl_ran_multinomial(r, K, N, p, n):
    p_b, p_o = p or _N
    n_b, n_o = n or _N
    norm = 0.0
    sum_p = 0.0
    sum_n = 0
    for k in range(K):
        norm += p_b[p_o + k]
    for k in range(K):
        if p_b[p_o + k] > 0.0:
            n_b[n_o + k] = gsl_ran_binomial(r, _fdiv(p_b[p_o + k], norm - sum_p), N - sum_n & 4294967295)
        else:
            n_b[n_o + k] = 0
        sum_p += p_b[p_o + k]
        sum_n = sum_n + n_b[n_o + k] & 4294967295

def gsl_ran_multinomial_pdf(K, p, n):
    return _exp(gsl_ran_multinomial_lnpdf(K, p, n))

def gsl_ran_multinomial_lnpdf(K, p, n):
    p_b, p_o = p or _N
    n_b, n_o = n or _N
    N = 0
    log_pdf = 0.0
    norm = 0.0
    for k in range(K):
        N = N + n_b[n_o + k] & 4294967295
    for k in range(K):
        norm += p_b[p_o + k]
    log_pdf = gsl_sf_lnfact(N)
    for k in range(K):
        if n_b[n_o + k] > 0:
            log_pdf += _log(p_b[p_o + k] / norm if norm else _fdiv(p_b[p_o + k], norm)) * n_b[n_o + k] - gsl_sf_lnfact(n_b[n_o + k])
    return log_pdf
from ..randist.binomial_tpe import gsl_ran_binomial
from ..specfunc.gamma_.gamma import gsl_sf_lnfact
