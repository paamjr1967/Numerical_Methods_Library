"""Translated from multifit_nlinear/fdfvv.c of the GNU Scientific Library 2.9.
Copyright (C) 2015 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv

def fdfvv(h, x, v, f, J, swts, fdf, fvv, work):
    n = fdf.n
    p = fdf.p
    hinv = 1.0 / h if h else _fdiv(1.0, h)
    for i in range(p):
        xi = x.data[0][x.data[1] + i * x.stride]
        vi = v.data[0][v.data[1] + i * v.stride]
        gsl_vector_set(work, i, xi + h * vi)
    status = gsl_multifit_nlinear_eval_f(fdf, work, swts, fvv)
    if status:
        return status
    for i in range(n):
        fi = f.data[0][f.data[1] + i * f.stride]
        fip = fvv.data[0][fvv.data[1] + i * fvv.stride]
        row = gsl_matrix_const_row(J, i)
        u = [0.0]
        gsl_blas_ddot(row.vector, v, (u, 0))
        fvvi = 2.0 * hinv * ((fip - fi) * hinv - u[0])
        gsl_vector_set(fvv, i, fvvi)
    return status

def gsl_multifit_nlinear_fdfvv(h, x, v, f, J, swts, fdf, fvv, work):
    return fdfvv(h, x, v, f, J, swts, fdf, fvv, work)
from ..blas.blas import gsl_blas_ddot
from ..matrix.rowcol import gsl_matrix_const_row
from ..multifit_nlinear.fdf import gsl_multifit_nlinear_eval_f
from ..vector.vector import gsl_vector_get, gsl_vector_set
