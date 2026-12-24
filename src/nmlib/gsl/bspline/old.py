"""Translated from bspline/old.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007, 2008, 2009 Patrick Alken
Copyright (C) 2008 Rhys Ulerich
GNU General Public License, version 3 or later.
"""

def gsl_bspline_ncoeffs(w):
    return gsl_bspline_ncontrol(w)

def gsl_bspline_knots(breakpts, w):
    return gsl_bspline_init_augment(breakpts, w)

def gsl_bspline_knots_uniform(a, b, w):
    return gsl_bspline_init_uniform(a, b, w)

def gsl_bspline_eval(x, B, w):
    return gsl_bspline_eval_basis(x, B, w)

def gsl_bspline_eval_nonzero(x, Bk, istart, iend, w):
    status = gsl_bspline_basis(x, Bk, istart, w)
    if status:
        return status
    iend[0][iend[1]] = istart[0][istart[1]] + w.spline_order - 1 & 18446744073709551615
    return 0

def gsl_bspline_deriv_eval(x, nderiv, dB, w):
    return gsl_bspline_eval_deriv_basis(x, nderiv, dB, w)

def gsl_bspline_deriv_eval_nonzero(x, nderiv, dB, istart, iend, w):
    status = gsl_bspline_basis_deriv(x, nderiv, dB, istart, w)
    if status:
        return status
    iend[0][iend[1]] = istart[0][istart[1]] + w.spline_order - 1 & 18446744073709551615
    return 0

def gsl_bspline_knots_greville(abscissae, w, abserr):
    return gsl_bspline_init_greville(abscissae, w, abserr)
from ..bspline.eval import gsl_bspline_basis, gsl_bspline_basis_deriv, gsl_bspline_eval_basis, gsl_bspline_eval_deriv_basis
from ..bspline.bspline import gsl_bspline_init_augment, gsl_bspline_init_uniform, gsl_bspline_ncontrol
from ..bspline.greville import gsl_bspline_init_greville
