"""Translated from multifit/robust_wfun.c of the GNU Scientific Library 2.9.
Copyright (C) 2013 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv
from .._types import gsl_multifit_robust_type

def bisquare(r, w):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        if abs(ri) < 1.0:
            gsl_vector_set(w, i, (1.0 - ri * ri) * (1.0 - ri * ri))
        else:
            gsl_vector_set(w, i, 0.0)
    return 0

def bisquare_dpsi(r, dpsi):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        if abs(ri) < 1.0:
            gsl_vector_set(dpsi, i, (1.0 - ri * ri) * (1.0 - 5.0 * ri * ri))
        else:
            gsl_vector_set(dpsi, i, 0.0)
    return 0

def cauchy(r, w):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        gsl_vector_set(w, i, _fdiv(1.0, 1.0 + ri * ri))
    return 0

def cauchy_dpsi(r, dpsi):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        rsq = ri * ri
        gsl_vector_set(dpsi, i, _fdiv(_fdiv(1.0 - rsq, 1.0 + rsq), 1.0 + rsq))
    return 0

def fair(r, w):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        gsl_vector_set(w, i, _fdiv(1.0, 1.0 + abs(ri)))
    return 0

def fair_dpsi(r, dpsi):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        gsl_vector_set(dpsi, i, _fdiv(_fdiv(1.0, 1.0 + abs(ri)), 1.0 + abs(ri)))
    return 0

def huber(r, w):
    n = r.size
    for i in range(n):
        absri = abs(r.data[0][r.data[1] + i * r.stride])
        if absri <= 1.0:
            gsl_vector_set(w, i, 1.0)
        else:
            gsl_vector_set(w, i, 1.0 / absri if absri else _fdiv(1.0, absri))
    return 0

def huber_dpsi(r, dpsi):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        if abs(ri) <= 1.0:
            gsl_vector_set(dpsi, i, 1.0)
        else:
            gsl_vector_set(dpsi, i, 0.0)
    return 0

def ols(r, w):
    gsl_vector_set_all(w, 1.0)
    return 0

def ols_dpsi(r, dpsi):
    gsl_vector_set_all(dpsi, 1.0)
    return 0

def welsch(r, w):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        gsl_vector_set(w, i, _exp(-ri * ri))
    return 0

def welsch_dpsi(r, dpsi):
    n = r.size
    for i in range(n):
        ri = r.data[0][r.data[1] + i * r.stride]
        gsl_vector_set(dpsi, i, (1.0 - 2.0 * ri * ri) * _exp(-ri * ri))
    return 0
bisquare_type = gsl_multifit_robust_type('bisquare', bisquare, bisquare_dpsi, 4.685)
cauchy_type = gsl_multifit_robust_type('cauchy', cauchy, cauchy_dpsi, 2.385)
fair_type = gsl_multifit_robust_type('fair', fair, fair_dpsi, 1.4)
huber_type = gsl_multifit_robust_type('huber', huber, huber_dpsi, 1.345)
ols_type = gsl_multifit_robust_type('ols', ols, ols_dpsi, 1.0)
welsch_type = gsl_multifit_robust_type('welsch', welsch, welsch_dpsi, 2.985)
gsl_multifit_robust_default = bisquare_type
gsl_multifit_robust_bisquare = bisquare_type
gsl_multifit_robust_cauchy = cauchy_type
gsl_multifit_robust_fair = fair_type
gsl_multifit_robust_huber = huber_type
gsl_multifit_robust_ols = ols_type
gsl_multifit_robust_welsch = welsch_type
from ..vector.vector import gsl_vector_get, gsl_vector_set
from ..vector.init import gsl_vector_set_all
