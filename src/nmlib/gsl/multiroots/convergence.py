"""Translated from multiroots/convergence.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_multiroot_test_delta(dx, x, epsabs, epsrel):
    ok = 1
    n = x.size
    if epsrel < 0.0:
        gsl_error('relative tolerance is negative', 13)
        return 13
    for i in range(n):
        xi = x.data[0][x.data[1] + i * x.stride]
        dxi = dx.data[0][dx.data[1] + i * dx.stride]
        tolerance = epsabs + epsrel * abs(xi)
        if abs(dxi) < tolerance or dxi == 0.0:
            ok = 1
        else:
            ok = 0
            break
    if ok:
        return 0
    return -2

def gsl_multiroot_test_residual(f, epsabs):
    residual = 0.0
    n = f.size
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        residual += abs(fi)
    if residual < epsabs:
        return 0
    return -2
from .._err import gsl_error
from ..vector.vector import gsl_vector_get
