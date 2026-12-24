"""Translated from multifit_nlinear/fdjac.c of the GNU Scientific Library 2.9.
Copyright (C) 2013, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def forward_jac(h, x, wts, fdf, f, J):
    status = 0
    for j in range(fdf.p):
        xj = x.data[0][x.data[1] + j * x.stride]
        v = gsl_matrix_column(J, j)
        delta = h * abs(xj)
        if delta == 0.0:
            delta = h
        gsl_vector_set(x, j, xj + delta)
        status += gsl_multifit_nlinear_eval_f(fdf, x, wts, v.vector)
        if status:
            return status
        gsl_vector_set(x, j, xj)
        delta = 1.0 / delta if delta else _fdiv(1.0, delta)
        for i in range(fdf.n):
            fnext = v.vector.data[0][v.vector.data[1] + i * v.vector.stride]
            fi = f.data[0][f.data[1] + i * f.stride]
            gsl_matrix_set(J, i, j, (fnext - fi) * delta)
    return status

def center_jac(h, x, wts, fdf, J, work):
    status = 0
    for j in range(fdf.p):
        xj = x.data[0][x.data[1] + j * x.stride]
        v = gsl_matrix_column(J, j)
        delta = h * abs(xj)
        if delta == 0.0:
            delta = h
        gsl_vector_set(x, j, xj + 0.5 * delta)
        status += gsl_multifit_nlinear_eval_f(fdf, x, wts, v.vector)
        if status:
            return status
        gsl_vector_set(x, j, xj - 0.5 * delta)
        status += gsl_multifit_nlinear_eval_f(fdf, x, wts, work)
        if status:
            return status
        gsl_vector_set(x, j, xj)
        delta = 1.0 / delta if delta else _fdiv(1.0, delta)
        for i in range(fdf.n):
            fnext = v.vector.data[0][v.vector.data[1] + i * v.vector.stride]
            fprev = work.data[0][work.data[1] + i * work.stride]
            gsl_matrix_set(J, i, j, (fnext - fprev) * delta)
    return status

def gsl_multifit_nlinear_df(h, fdtype, x, wts, fdf, f, J, work):
    if fdtype == 0:
        status = forward_jac(h, x, wts, fdf, f, J)
    elif fdtype == 1:
        status = center_jac(h, x, wts, fdf, J, work)
    else:
        gsl_error('invalid specified fdtype', 4)
        return 4
    return status
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_column
from ..matrix.matrix import gsl_matrix_set
from ..multifit_nlinear.fdf import gsl_multifit_nlinear_eval_f
from ..vector.vector import gsl_vector_get, gsl_vector_set
