"""Translated from specfunc/mathieu_workspace.c of the GNU Scientific Library 2.9.
Copyright (C) 2003 Lowell Johnson
Author:  L. Johnson
GNU General Public License, version 3 or later.
"""
from .._rt import _i32, _int, _pow
from .._types import gsl_sf_mathieu_workspace

def gsl_sf_mathieu_alloc(nn, qq):
    even_order = nn // 2 + 1
    odd_order = (nn + 1) // 2
    extra_values = _int(2.1 * _pow(abs(qq), 0.37)) + 9 & 4294967295
    extra_values = extra_values + 20 & 4294967295
    if nn + 1 == 0:
        gsl_error('matrix dimension must be positive integer', 4)
        return None
    workspace = gsl_sf_mathieu_workspace()
    if workspace is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    even_order = even_order + extra_values & 4294967295
    odd_order = odd_order + extra_values & 4294967295
    workspace.size = nn
    workspace.even_order = even_order
    workspace.odd_order = odd_order
    workspace.extra_values = _i32(extra_values)
    workspace.aa = ([0.0] * (nn + 1), 0)
    if workspace.aa is None:
        gsl_error('Error allocating memory for characteristic a values', 8)
        return None
    workspace.bb = ([0.0] * (nn + 1), 0)
    if workspace.bb is None:
        gsl_error('Error allocating memory for characteristic b values', 8)
        return None
    workspace.dd = ([0.0] * even_order, 0)
    if workspace.dd is None:
        gsl_error('failed to allocate space for diagonal', 8)
        return None
    workspace.ee = ([0.0] * even_order, 0)
    if workspace.ee is None:
        gsl_error('failed to allocate space for diagonal', 8)
        return None
    workspace.tt = ([0.0] * (3 * even_order), 0)
    if workspace.tt is None:
        gsl_error('failed to allocate space for diagonal', 8)
        return None
    workspace.e2 = ([0.0] * even_order, 0)
    if workspace.e2 is None:
        gsl_error('failed to allocate space for diagonal', 8)
        return None
    workspace.zz = ([0.0] * (even_order * even_order), 0)
    if workspace.zz is None:
        gsl_error('failed to allocate space for diagonal', 8)
        return None
    workspace.eval = gsl_vector_alloc(even_order)
    if workspace.eval is None:
        gsl_error('failed to allocate space for eval', 8)
        return None
    workspace.evec = gsl_matrix_alloc(even_order, even_order)
    if workspace.evec is None:
        gsl_vector_free(workspace.eval)
        gsl_error('failed to allocate space for evec', 8)
        return None
    workspace.wmat = gsl_eigen_symmv_alloc(even_order)
    if workspace.wmat is None:
        gsl_matrix_free(workspace.evec)
        gsl_vector_free(workspace.eval)
        gsl_error('failed to allocate space for wmat', 8)
        return None
    return workspace

def gsl_sf_mathieu_free(workspace):
    if not workspace is not None:
        return
    gsl_vector_free(workspace.eval)
    gsl_matrix_free(workspace.evec)
    gsl_eigen_symmv_free(workspace.wmat)
from ..eigen.symmv import gsl_eigen_symmv_alloc, gsl_eigen_symmv_free
from .._err import gsl_error
from ..matrix.init import gsl_matrix_alloc, gsl_matrix_free
from ..vector.init import gsl_vector_alloc, gsl_vector_free
