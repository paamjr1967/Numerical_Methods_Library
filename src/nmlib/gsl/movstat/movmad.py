"""Translated from movstat/movmad.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_mad(endtype, x, xmedian, xmad, w):
    if x.size != xmedian.size:
        gsl_error('x and xmedian vectors must have same length', 19)
        return 19
    elif x.size != xmad.size:
        gsl_error('x and xmad vectors must have same length', 19)
        return 19
    else:
        scale = [1.482602218505602]
        status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_mad, (scale, 0), xmedian, xmad, w)
        return status

def gsl_movstat_mad0(endtype, x, xmedian, xmad, w):
    if x.size != xmedian.size:
        gsl_error('x and xmedian vectors must have same length', 19)
        return 19
    elif x.size != xmad.size:
        gsl_error('x and xmad vectors must have same length', 19)
        return 19
    else:
        scale = [1.0]
        status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_mad, (scale, 0), xmedian, xmad, w)
        return status
from .._err import gsl_error
from ..movstat.madacc import gsl_movstat_accum_mad
from ..movstat.apply import gsl_movstat_apply_accum
