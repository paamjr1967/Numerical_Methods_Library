"""Translated from movstat/movmedian.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_median(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_median, None, y, None, w)
    return status
from ..movstat.medacc import gsl_movstat_accum_median
from ..movstat.apply import gsl_movstat_apply_accum
