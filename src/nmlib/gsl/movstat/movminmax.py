"""Translated from movstat/movminmax.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_minmax(endtype, x, y_min, y_max, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_minmax, None, y_min, y_max, w)
    return status

def gsl_movstat_min(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_min, None, y, None, w)
    return status

def gsl_movstat_max(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_max, None, y, None, w)
    return status
from ..movstat.mmacc import gsl_movstat_accum_max, gsl_movstat_accum_min, gsl_movstat_accum_minmax
from ..movstat.apply import gsl_movstat_apply_accum
