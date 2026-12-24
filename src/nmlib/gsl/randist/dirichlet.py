"""Translated from randist/dirichlet.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 2002 Gavin E. Crooks <gec@compbio.berkeley.edu>
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _exp, _fdiv, _log

def gsl_ran_dirichlet(r, K, alpha, theta):
    alpha_b, alpha_o = alpha or _N
    theta_b, theta_o = theta or _N
    norm = 0.0
    for i in range(K):
        theta_b[theta_o + i] = gsl_ran_gamma(r, alpha_b[alpha_o + i], 1.0)
    for i in range(K):
        norm += theta_b[theta_o + i]
    if norm < 1.4916681462400413e-154:
        ran_dirichlet_small(r, K, alpha, theta)
        return
    for i in range(K):
        theta_b[theta_o + i] = theta_b[theta_o + i] / norm if norm else _fdiv(theta_b[theta_o + i], norm)

def ran_dirichlet_small(r, K, alpha, theta):
    alpha_b, alpha_o = alpha or _N
    theta_b, theta_o = theta or _N
    norm = 0.0
    umax = 0.0
    for i in range(K):
        u = _fdiv(_log(gsl_rng_uniform_pos(r)), alpha_b[alpha_o + i])
        theta_b[theta_o + i] = u
        if u > umax or i == 0:
            umax = u
    for i in range(K):
        theta_b[theta_o + i] = _exp(theta_b[theta_o + i] - umax)
    for i in range(K):
        theta_b[theta_o + i] = theta_b[theta_o + i] * gsl_ran_gamma(r, alpha_b[alpha_o + i] + 1.0, 1.0)
    for i in range(K):
        norm += theta_b[theta_o + i]
    for i in range(K):
        theta_b[theta_o + i] = theta_b[theta_o + i] / norm if norm else _fdiv(theta_b[theta_o + i], norm)

def gsl_ran_dirichlet_pdf(K, alpha, theta):
    return _exp(gsl_ran_dirichlet_lnpdf(K, alpha, theta))

def gsl_ran_dirichlet_lnpdf(K, alpha, theta):
    alpha_b, alpha_o = alpha or _N
    theta_b, theta_o = theta or _N
    log_p = 0.0
    sum_alpha = 0.0
    for i in range(K):
        log_p += (alpha_b[alpha_o + i] - 1.0) * _log(theta_b[theta_o + i])
    for i in range(K):
        sum_alpha += alpha_b[alpha_o + i]
    log_p += gsl_sf_lngamma(sum_alpha)
    for i in range(K):
        log_p -= gsl_sf_lngamma(alpha_b[alpha_o + i])
    return log_p
from ..randist.gamma import gsl_ran_gamma
from ..rng.inline import gsl_rng_uniform_pos
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
