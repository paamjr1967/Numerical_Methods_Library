"""Translated from multilarge_nlinear/convergence.c of the GNU Scientific Library 2.9.
Copyright (C) 2015 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_multilarge_nlinear_test(xtol, gtol, ftol, info, w):
    info[0][info[1]] = 0
    status = gsl_multifit_test_delta(w.dx, w.x, xtol * xtol, xtol)
    if status == 0:
        info[0][info[1]] = 1
        return 0
    gnorm = scaled_infnorm(w.x, w.g)
    fnorm = gsl_blas_dnrm2(w.f)
    phi = 0.5 * fnorm * fnorm
    if gnorm <= gtol * (phi if phi > 1.0 else 1.0):
        info[0][info[1]] = 2
        return 0
    return -2

def scaled_infnorm(x, g):
    n = x.size
    norm = 0.0
    for i in range(n):
        xi = x.data[0][x.data[1] + i * x.stride] if x.data[0][x.data[1] + i * x.stride] > 1.0 else 1.0
        gi = g.data[0][g.data[1] + i * g.stride]
        tmp = abs(xi * gi)
        if tmp > norm:
            norm = tmp
    return norm
from ..blas.blas import gsl_blas_dnrm2
from ..multifit.convergence import gsl_multifit_test_delta
from ..vector.vector import gsl_vector_get
