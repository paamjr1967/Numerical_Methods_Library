"""Translated from cdf/tdist.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Jason H. Stover.
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _pow, _sqrt

def gsl_cdf_tdist_P(x, nu):
    if abs(x) < _sqrt(nu):
        u = x * x / nu if nu else _fdiv(x * x, nu)
        f = _fdiv(u, 1.0 + u)
        if x >= 0.0:
            P = 0.5 + 0.5 * gsl_sf_beta_inc(0.5, nu / 2.0, f)
        else:
            P = 0.5 * gsl_sf_beta_inc_Q(0.5, nu / 2.0, f)
    else:
        logr = 0.5 * _log(nu) - _log(abs(x))
        if logr < -333.0:
            a = nu / 2.0
            r = _fdiv(_sqrt(nu), abs(x))
            tail = _fdiv(0.5 * _pow(r, nu), a * gsl_sf_beta(a, 0.5)) if r >= 2.2250738585072014e-308 and a >= 2.2250738585072014e-308 else 0.5 * _exp(nu * logr - _log(a) - gsl_sf_lnbeta(a, 0.5))
            P = tail if x < 0.0 else 1.0 - tail
        else:
            r = _fdiv(_sqrt(nu), abs(x))
            v = r * r
            e = _fdiv(v, 1.0 + v)
            if x >= 0.0:
                P = 1.0 - 0.5 * gsl_sf_beta_inc(nu / 2.0, 0.5, e)
            else:
                P = 0.5 * gsl_sf_beta_inc(nu / 2.0, 0.5, e)
    return P

def gsl_cdf_tdist_Q(x, nu):
    return gsl_cdf_tdist_P(-x, nu)
from ..specfunc.gamma_.beta import gsl_sf_beta
from ..specfunc.gamma_.beta_inc import gsl_sf_beta_inc, gsl_sf_beta_inc_Q
from ..specfunc.gamma_.lnbeta import gsl_sf_lnbeta
