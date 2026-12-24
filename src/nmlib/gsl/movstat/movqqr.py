"""Translated from movstat/movqqr.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""

def gsl_movstat_qqr(endtype, x, q, xqqr, w):
    if x.size != xqqr.size:
        gsl_error('x and xqqr vectors must have same length', 19)
        return 19
    elif q < 0.0 or q > 0.5:
        gsl_error('q must be between 0 and 0.5', 1)
        return 1
    else:
        qq = [q]
        status = gsl_movstat_apply_accum(endtype, x, gsl_movstat_accum_qqr, (qq, 0), xqqr, None, w)
        return status
from .._err import gsl_error
from ..movstat.qqracc import gsl_movstat_accum_qqr
from ..movstat.apply import gsl_movstat_apply_accum
