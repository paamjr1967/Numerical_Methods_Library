"""Translated from multimin/convergence.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Fabrice Rossi
GNU General Public License, version 3 or later.
"""

def gsl_multimin_test_gradient(g, epsabs):
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    norm = gsl_blas_dnrm2(g)
    if norm < epsabs:
        return 0
    return -2

def gsl_multimin_test_size(size, epsabs):
    if epsabs < 0.0:
        gsl_error('absolute tolerance is negative', 13)
        return 13
    if size < epsabs:
        return 0
    return -2
from ..blas.blas import gsl_blas_dnrm2
from .._err import gsl_error
