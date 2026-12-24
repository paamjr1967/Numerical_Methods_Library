"""Translated from movstat/alloc.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem
from .._types import gsl_movstat_workspace

def gsl_movstat_alloc(K):
    H = K // 2
    return gsl_movstat_alloc_with_size(0, H, H)

def gsl_movstat_alloc2(H, J):
    return gsl_movstat_alloc_with_size(0, H, J)

def gsl_movstat_alloc_with_size(accum_state_size, H, J):
    state_size = accum_state_size
    w = gsl_movstat_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.H = H
    w.J = J
    w.K = H + J + 1
    if state_size == 0:
        state_size = state_size if state_size > gsl_movstat_accum_mad.size(w.K) else gsl_movstat_accum_mad.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_mean.size(w.K) else gsl_movstat_accum_mean.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_min.size(w.K) else gsl_movstat_accum_min.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_sum.size(w.K) else gsl_movstat_accum_sum.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_median.size(w.K) else gsl_movstat_accum_median.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_Qn.size(w.K) else gsl_movstat_accum_Qn.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_qqr.size(w.K) else gsl_movstat_accum_qqr.size(w.K)
        state_size = state_size if state_size > gsl_movstat_accum_Sn.size(w.K) else gsl_movstat_accum_Sn.size(w.K)
    w.state = _Mem(state_size)
    if w.state is None:
        gsl_movstat_free(w)
        gsl_error('failed to allocate space for accumulator state', 8)
        return None
    w.work = ([0.0] * w.K, 0)
    if w.work is None:
        gsl_movstat_free(w)
        gsl_error('failed to allocate space for work', 8)
        return None
    w.state_size = state_size
    return w

def gsl_movstat_free(w):
    pass
from .._err import gsl_error
from ..movstat.qnacc import gsl_movstat_accum_Qn
from ..movstat.snacc import gsl_movstat_accum_Sn
from ..movstat.madacc import gsl_movstat_accum_mad
from ..movstat.mvacc import gsl_movstat_accum_mean
from ..movstat.medacc import gsl_movstat_accum_median
from ..movstat.mmacc import gsl_movstat_accum_min
from ..movstat.qqracc import gsl_movstat_accum_qqr
from ..movstat.sumacc import gsl_movstat_accum_sum
