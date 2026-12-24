"""Translated from movstat/movsum.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_sum(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_sum, None, y, None, w)
    return status
from ..movstat.sumacc import gsl_movstat_accum_sum
from ..movstat.apply import gsl_movstat_apply_accum
