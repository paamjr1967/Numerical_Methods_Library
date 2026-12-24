"""Translated from cheb/integ.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def gsl_cheb_calc_integ(integ, f):
    n = f.order + 1
    con = 0.25 * (f.b - f.a)
    if integ.order != f.order:
        gsl_error('order of chebyshev series must be equal', 8)
        return 8
    integ.a = f.a
    integ.b = f.b
    if n == 1:
        integ.c[0][integ.c[1]] = 0.0
    elif n == 2:
        integ.c[0][integ.c[1] + 1] = con * f.c[0][f.c[1]]
        integ.c[0][integ.c[1]] = 2.0 * integ.c[0][integ.c[1] + 1]
    else:
        sum = 0.0
        fac = 1.0
        for i in range(1, (n - 2 & 18446744073709551615) + 1):
            integ.c[0][integ.c[1] + i] = _fdiv(con * (f.c[0][f.c[1] + (i - 1)] - f.c[0][f.c[1] + (i + 1)]), float(i))
            sum += fac * integ.c[0][integ.c[1] + i]
            fac = -fac
        integ.c[0][integ.c[1] + (n - 1)] = _fdiv(con * f.c[0][f.c[1] + (n - 2)], n - 1.0)
        sum += fac * integ.c[0][integ.c[1] + (n - 1)]
        integ.c[0][integ.c[1]] = 2.0 * sum
    return 0
from .._err import gsl_error
