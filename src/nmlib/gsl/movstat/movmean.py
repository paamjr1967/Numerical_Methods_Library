"""Translated from movstat/movmean.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_mean(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_mean, None, y, None, w)
    return status
from ..movstat.mvacc import gsl_movstat_accum_mean
from ..movstat.apply import gsl_movstat_apply_accum
