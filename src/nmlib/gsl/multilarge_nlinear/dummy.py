"""Translated from multilarge_nlinear/dummy.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import gsl_multilarge_nlinear_solver

def dummy_alloc(n, p):
    return None

def dummy_free(vstate):
    pass

def dummy_init(vtrust_state, vstate):
    return 0

def dummy_presolve(mu, vtrust_state, vstate):
    return 0

def dummy_solve(g, x, vtrust_state, vstate):
    return 0

def dummy_rcond(rcond, JTJ, vstate):
    rcond[0][rcond[1]] = 0.0
    return 0

def dummy_covar(JTJ, covar, vstate):
    gsl_matrix_set_zero(covar)
    return 0
dummy_type = gsl_multilarge_nlinear_solver('dummy', dummy_alloc, dummy_init, dummy_presolve, dummy_solve, dummy_rcond, dummy_covar, dummy_free)
gsl_multilarge_nlinear_solver_none = dummy_type
from ..matrix.init import gsl_matrix_set_zero
