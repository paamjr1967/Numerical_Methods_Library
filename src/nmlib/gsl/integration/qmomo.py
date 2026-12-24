"""Translated from integration/qmomo.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _pow
from .._types import gsl_integration_qaws_table

def gsl_integration_qaws_table_alloc(alpha, beta, mu, nu):
    if alpha < -1.0:
        gsl_error('alpha must be greater than -1.0', 4)
        return None
    if beta < -1.0:
        gsl_error('beta must be greater than -1.0', 4)
        return None
    if mu != 0 and mu != 1:
        gsl_error('mu must be 0 or 1', 4)
        return None
    if nu != 0 and nu != 1:
        gsl_error('nu must be 0 or 1', 4)
        return None
    t = gsl_integration_qaws_table()
    if t is None:
        gsl_error('failed to allocate space for qaws_table struct', 8)
        return None
    t.alpha = alpha
    t.beta = beta
    t.mu = mu
    t.nu = nu
    initialise((t.ri, 0), (t.rj, 0), (t.rg, 0), (t.rh, 0), alpha, beta)
    return t

def gsl_integration_qaws_table_set(t, alpha, beta, mu, nu):
    if alpha < -1.0:
        gsl_error('alpha must be greater than -1.0', 4)
        return 4
    if beta < -1.0:
        gsl_error('beta must be greater than -1.0', 4)
        return 4
    if mu != 0 and mu != 1:
        gsl_error('mu must be 0 or 1', 4)
        return 4
    if nu != 0 and nu != 1:
        gsl_error('nu must be 0 or 1', 4)
        return 4
    t.alpha = alpha
    t.beta = beta
    t.mu = mu
    t.nu = nu
    initialise((t.ri, 0), (t.rj, 0), (t.rg, 0), (t.rh, 0), alpha, beta)
    return 0

def gsl_integration_qaws_table_free(t):
    if not t is not None:
        return

def initialise(ri, rj, rg, rh, alpha, beta):
    ri_b, ri_o = ri or _N
    rj_b, rj_o = rj or _N
    rg_b, rg_o = rg or _N
    rh_b, rh_o = rh or _N
    alpha_p1 = alpha + 1.0
    beta_p1 = beta + 1.0
    alpha_p2 = alpha + 2.0
    beta_p2 = beta + 2.0
    r_alpha = _pow(2.0, alpha_p1)
    r_beta = _pow(2.0, beta_p1)
    ri_b[ri_o] = r_alpha / alpha_p1 if alpha_p1 else _fdiv(r_alpha, alpha_p1)
    ri_b[ri_o + 1] = ri_b[ri_o] * alpha / alpha_p2 if alpha_p2 else _fdiv(ri_b[ri_o] * alpha, alpha_p2)
    an = 2.0
    anm1 = 1.0
    for i in range(2, 25):
        ri_b[ri_o + i] = _fdiv(-(r_alpha + an * (an - alpha_p2) * ri_b[ri_o + (i - 1)]), anm1 * (an + alpha_p1))
        anm1 = an
        an = an + 1.0
    rj_b[rj_o] = r_beta / beta_p1 if beta_p1 else _fdiv(r_beta, beta_p1)
    rj_b[rj_o + 1] = rj_b[rj_o] * beta / beta_p2 if beta_p2 else _fdiv(rj_b[rj_o] * beta, beta_p2)
    an = 2.0
    anm1 = 1.0
    for i in range(2, 25):
        rj_b[rj_o + i] = _fdiv(-(r_beta + an * (an - beta_p2) * rj_b[rj_o + (i - 1)]), anm1 * (an + beta_p1))
        anm1 = an
        an = an + 1.0
    rg_b[rg_o] = -ri_b[ri_o] / alpha_p1 if alpha_p1 else _fdiv(-ri_b[ri_o], alpha_p1)
    rg_b[rg_o + 1] = -rg_b[rg_o] - _fdiv(2.0 * r_alpha, alpha_p2 * alpha_p2)
    an = 2.0
    anm1 = 1.0
    for i in range(2, 25):
        rg_b[rg_o + i] = _fdiv(-(an * (an - alpha_p2) * rg_b[rg_o + (i - 1)] - an * ri_b[ri_o + (i - 1)] + anm1 * ri_b[ri_o + i]), anm1 * (an + alpha_p1))
        anm1 = an
        an = an + 1.0
    rh_b[rh_o] = -rj_b[rj_o] / beta_p1 if beta_p1 else _fdiv(-rj_b[rj_o], beta_p1)
    rh_b[rh_o + 1] = -rh_b[rh_o] - _fdiv(2.0 * r_beta, beta_p2 * beta_p2)
    an = 2.0
    anm1 = 1.0
    for i in range(2, 25):
        rh_b[rh_o + i] = _fdiv(-(an * (an - beta_p2) * rh_b[rh_o + (i - 1)] - an * rj_b[rj_o + (i - 1)] + anm1 * rj_b[rj_o + i]), anm1 * (an + beta_p1))
        anm1 = an
        an = an + 1.0
    for i in range(1, 25, 2):
        rj_b[rj_o + i] *= -1.0
        rh_b[rh_o + i] *= -1.0
from .._err import gsl_error
