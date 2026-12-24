"""Translated from linalg/inline.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_linalg_givens(a, b, c, s):
    if b == 0.0:
        c[0][c[1]] = 1.0
        s[0][s[1]] = 0.0
    elif abs(b) > abs(a):
        t = -a / b if b else _fdiv(-a, b)
        s1 = _fdiv(1.0, _sqrt(1.0 + t * t))
        s[0][s[1]] = s1
        c[0][c[1]] = s1 * t
    else:
        t = -b / a if a else _fdiv(-b, a)
        c1 = _fdiv(1.0, _sqrt(1.0 + t * t))
        c[0][c[1]] = c1
        s[0][s[1]] = c1 * t

def gsl_linalg_givens_gv(v, i, j, c, s):
    vi = v.data[0][v.data[1] + i * v.stride]
    vj = v.data[0][v.data[1] + j * v.stride]
    gsl_vector_set(v, i, c * vi - s * vj)
    gsl_vector_set(v, j, s * vi + c * vj)
from ..vector.vector import gsl_vector_get, gsl_vector_set
