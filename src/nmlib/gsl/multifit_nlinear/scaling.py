"""Translated from multifit_nlinear/scaling.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import gsl_multifit_nlinear_scale

def init_diag_levenberg(J, diag):
    gsl_vector_set_all(diag, 1.0)
    return 0

def update_diag_levenberg(J, diag):
    return 0

def init_diag_marquardt(J, diag):
    return update_diag_marquardt(J, diag)

def update_diag_marquardt(J, diag):
    p = J.size2
    for j in range(p):
        v = gsl_matrix_const_column(J, j)
        norm = gsl_blas_dnrm2(v.vector)
        if norm == 0.0:
            norm = 1.0
        gsl_vector_set(diag, j, norm)
    return 0

def init_diag_more(J, diag):
    gsl_vector_set_zero(diag)
    status = update_diag_more(J, diag)
    return status

def update_diag_more(J, diag):
    p = J.size2
    for j in range(p):
        v = gsl_matrix_const_column(J, j)
        norm = gsl_blas_dnrm2(v.vector)
        diagj = gsl_vector_ptr(diag, j)
        if norm == 0.0:
            norm = 1.0
        diagj[0][diagj[1]] = diagj[0][diagj[1]] if diagj[0][diagj[1]] > norm else norm
    return 0
levenberg_type = gsl_multifit_nlinear_scale('levenberg', init_diag_levenberg, update_diag_levenberg)
marquardt_type = gsl_multifit_nlinear_scale('marquardt', init_diag_marquardt, update_diag_marquardt)
more_type = gsl_multifit_nlinear_scale('more', init_diag_more, update_diag_more)
gsl_multifit_nlinear_scale_levenberg = levenberg_type
gsl_multifit_nlinear_scale_marquardt = marquardt_type
gsl_multifit_nlinear_scale_more = more_type
from ..blas.blas import gsl_blas_dnrm2
from ..matrix.rowcol import gsl_matrix_const_column
from ..vector.vector import gsl_vector_ptr, gsl_vector_set
from ..vector.init import gsl_vector_set_all, gsl_vector_set_zero
