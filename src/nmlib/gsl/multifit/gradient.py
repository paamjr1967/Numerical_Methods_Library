"""Translated from multifit/gradient.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""

def gsl_multifit_gradient(J, f, g):
    status = gsl_blas_dgemv(112, 1.0, J, f, 0.0, g)
    return status
from ..blas.blas import gsl_blas_dgemv
