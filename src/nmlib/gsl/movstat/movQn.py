"""Translated from movstat/movQn.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_Qn(endtype, x, xscale, w):
    status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_Qn, None, xscale, None, w)
    return status
from ..movstat.qnacc import gsl_movstat_accum_Qn
from ..movstat.apply import gsl_movstat_apply_accum
