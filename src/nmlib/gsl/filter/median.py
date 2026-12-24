"""Translated from filter/median.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import gsl_filter_median_workspace

def gsl_filter_median_alloc(K):
    H = K // 2
    w = gsl_filter_median_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.movstat_workspace_p = gsl_movstat_alloc(2 * H + 1)
    if w.movstat_workspace_p is None:
        gsl_filter_median_free(w)
        gsl_error('failed to allocate space for movstat workspace', 8)
        return None
    return w

def gsl_filter_median_free(w):
    if w.movstat_workspace_p is not None:
        gsl_movstat_free(w.movstat_workspace_p)

def gsl_filter_median(endtype, x, y, w):
    status = gsl_movstat_median(endtype, x, y, w.movstat_workspace_p)
    return status
from .._err import gsl_error
from ..movstat.alloc import gsl_movstat_alloc, gsl_movstat_free
from ..movstat.movmedian import gsl_movstat_median
