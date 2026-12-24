"""Translated from movstat/movvariance.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_variance(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_variance, None, y, None, w)
    return status

def gsl_movstat_sd(endtype, x, y, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_sd, None, y, None, w)
    return status
from ..movstat.mvacc import gsl_movstat_accum_sd, gsl_movstat_accum_variance
from ..movstat.apply import gsl_movstat_apply_accum
