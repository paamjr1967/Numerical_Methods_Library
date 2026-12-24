"""Translated from multifit/fdjac.c of the GNU Scientific Library 2.9.
Copyright (C) 2013 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def fdjac(x, wts, fdf, f, J):
    status = 0
    epsfcn = 0.0
    eps = _sqrt(epsfcn if epsfcn > 2.220446049250313e-16 else 2.220446049250313e-16)
    for j in range(fdf.p):
        xj = x.data[0][x.data[1] + j * x.stride]
        v = gsl_matrix_column(J, j)
        h = eps * abs(xj)
        if h == 0.0:
            h = eps
        gsl_vector_set(x, j, xj + h)
        status += gsl_multifit_eval_wf(fdf, x, wts, v.vector)
        if status:
            return status
        gsl_vector_set(x, j, xj)
        h = 1.0 / h if h else _fdiv(1.0, h)
        for i in range(fdf.n):
            fnext = v.vector.data[0][v.vector.data[1] + i * v.vector.stride]
            fi = f.data[0][f.data[1] + i * f.stride]
            gsl_matrix_set(J, i, j, (fnext - fi) * h)
    return status

def gsl_multifit_fdfsolver_dif_df(x, wts, fdf, f, J):
    return fdjac(x, wts, fdf, f, J)

def gsl_multifit_fdfsolver_dif_fdf(x, fdf, f, J):
    status = 0
    status = gsl_multifit_eval_wf(fdf, x, None, f)
    if status:
        return status
    status = fdjac(x, None, fdf, f, J)
    if status:
        return status
    return status
from ..matrix.rowcol import gsl_matrix_column
from ..matrix.matrix import gsl_matrix_set
from ..multifit.fdfsolver import gsl_multifit_eval_wf
from ..vector.vector import gsl_vector_get, gsl_vector_set
