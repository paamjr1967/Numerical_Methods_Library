"""Translated from cheb/deriv.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_cheb_calc_deriv(deriv, f):
    n = f.order + 1
    con = _fdiv(2.0, f.b - f.a)
    if deriv.order != f.order:
        gsl_error('order of chebyshev series must be equal', 8)
        return 8
    deriv.a = f.a
    deriv.b = f.b
    deriv.c[0][deriv.c[1] + (n - 1)] = 0.0
    if n > 1:
        deriv.c[0][deriv.c[1] + (n - 2)] = 2.0 * (n - 1.0) * f.c[0][f.c[1] + (n - 1)]
        i = n
        while i >= 3:
            deriv.c[0][deriv.c[1] + (i - 3)] = deriv.c[0][deriv.c[1] + (i - 1)] + 2.0 * (i - 2.0) * f.c[0][f.c[1] + (i - 2)]
            i = i - 1 & 18446744073709551615
        for i in range(n):
            deriv.c[0][deriv.c[1] + i] *= con
    return 0
from .._err import gsl_error
