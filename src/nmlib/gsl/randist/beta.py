"""Translated from randist/beta.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _log, _pow

def gsl_ran_beta(r, a, b):
    if a <= 1.0 and b <= 1.0:
        while True:
            U = gsl_rng_uniform_pos(r)
            V = gsl_rng_uniform_pos(r)
            X = _pow(U, 1.0 / a if a else _fdiv(1.0, a))
            Y = _pow(V, 1.0 / b if b else _fdiv(1.0, b))
            if X + Y <= 1.0:
                if X + Y > 0.0:
                    return _fdiv(X, X + Y)
                else:
                    logX = _log(U) / a if a else _fdiv(_log(U), a)
                    logY = _log(V) / b if b else _fdiv(_log(V), b)
                    logM = logX if logX > logY else logY
                    logX -= logM
                    logY -= logM
                    return _exp(logX - _log(_exp(logX) + _exp(logY)))
    else:
        x1 = gsl_ran_gamma(r, a, 1.0)
        x2 = gsl_ran_gamma(r, b, 1.0)
        return _fdiv(x1, x1 + x2)

def gsl_ran_beta_pdf(x, a, b):
    if x < 0.0 or x > 1.0:
        return 0.0
    else:
        gab = gsl_sf_lngamma(a + b)
        ga = gsl_sf_lngamma(a)
        gb = gsl_sf_lngamma(b)
        if x == 0.0 or x == 1.0:
            if a > 1.0 and b > 1.0:
                p = 0.0
            else:
                p = _exp(gab - ga - gb) * _pow(x, a - 1.0) * _pow(1.0 - x, b - 1.0)
        else:
            p = _exp(gab - ga - gb + _log(x) * (a - 1.0) + gsl_sf_log1p(-x) * (b - 1.0))
        return p
from ..randist.gamma import gsl_ran_gamma
from ..rng.inline import gsl_rng_uniform_pos
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
from ..specfunc.log_.log1p import gsl_sf_log1p
