"""Translated from multilarge_nlinear/scaling.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _sqrt
from .._types import gsl_multilarge_nlinear_scale

def init_diag_levenberg(JTJ, diag):
    gsl_vector_set_all(diag, 1.0)
    return 0

def update_diag_levenberg(JTJ, diag):
    return 0

def init_diag_marquardt(JTJ, diag):
    return update_diag_marquardt(JTJ, diag)

def update_diag_marquardt(JTJ, diag):
    p = JTJ.size2
    for j in range(p):
        Jjj = JTJ.data[0][JTJ.data[1] + j * JTJ.tda + j]
        if Jjj <= 0.0:
            norm = 1.0
        else:
            norm = _sqrt(Jjj)
        gsl_vector_set(diag, j, norm)
    return 0

def init_diag_more(JTJ, diag):
    gsl_vector_set_zero(diag)
    status = update_diag_more(JTJ, diag)
    return status

def update_diag_more(JTJ, diag):
    p = JTJ.size2
    for j in range(p):
        Jjj = JTJ.data[0][JTJ.data[1] + j * JTJ.tda + j]
        diagj = gsl_vector_ptr(diag, j)
        if Jjj <= 0.0:
            norm = 1.0
        else:
            norm = _sqrt(Jjj)
        diagj[0][diagj[1]] = diagj[0][diagj[1]] if diagj[0][diagj[1]] > norm else norm
    return 0
levenberg_type = gsl_multilarge_nlinear_scale('levenberg', init_diag_levenberg, update_diag_levenberg)
marquardt_type = gsl_multilarge_nlinear_scale('marquardt', init_diag_marquardt, update_diag_marquardt)
more_type = gsl_multilarge_nlinear_scale('more', init_diag_more, update_diag_more)
gsl_multilarge_nlinear_scale_levenberg = levenberg_type
gsl_multilarge_nlinear_scale_marquardt = marquardt_type
gsl_multilarge_nlinear_scale_more = more_type
from ..matrix.matrix import gsl_matrix_get
from ..vector.vector import gsl_vector_ptr, gsl_vector_set
from ..vector.init import gsl_vector_set_all, gsl_vector_set_zero
