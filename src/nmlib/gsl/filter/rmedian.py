"""Translated from filter/rmedian.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Mem, _Struct, _cptr, _pn, _ps
from .._types import gsl_filter_rmedian_workspace, gsl_movstat_accum

class rmedian_state_t(_Struct):
    __slots__ = ('minmax_acc', 'minmax_state')

    def __init__(self, minmax_acc=None, minmax_state=None):
        self.minmax_acc = minmax_acc
        self.minmax_state = minmax_state

    def copy(self):
        return rmedian_state_t(self.minmax_acc, self.minmax_state)

def gsl_filter_rmedian_alloc(K):
    w = gsl_filter_rmedian_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.H = K // 2
    w.K = 2 * w.H + 1
    w.minmaxacc = gsl_movstat_accum_minmax
    w.window = ([0.0] * w.K, 0)
    if w.window is None:
        gsl_filter_rmedian_free(w)
        gsl_error('failed to allocate space for window', 8)
        return None
    state_size = rmedian_size(w.H + 1)
    w.state = _Mem(state_size)
    if w.state is None:
        gsl_filter_rmedian_free(w)
        gsl_error('failed to allocate space for min/max state', 8)
        return None
    w.movstat_workspace_p = gsl_movstat_alloc_with_size(state_size, 0, w.H)
    if not w.movstat_workspace_p is not None:
        gsl_filter_rmedian_free(w)
        gsl_error('failed to allocate space for movstat workspace', 8)
        return None
    return w

def gsl_filter_rmedian_free(w):
    if w.movstat_workspace_p is not None:
        gsl_movstat_free(w.movstat_workspace_p)

def gsl_filter_rmedian(endtype, x, y, w):
    if x.size != y.size:
        gsl_error('input and output vectors must have same length', 19)
        return 19
    else:
        status = 0
        n = x.size
        H = w.H
        yprev = [0.0]
        wsize = gsl_movstat_fill(endtype, x, 0, H, H, w.window)
        yprev[0] = gsl_stats_median(w.window, 1, wsize)
        gsl_vector_set(y, 0, yprev[0])
        if x.size > 1:
            xv = gsl_vector_const_subvector(x, 1, n - 1 & 18446744073709551615)
            yv = gsl_vector_subvector(y, 1, n - 1 & 18446744073709551615)
            status = gsl_movstat_apply_accum(endtype, xv.vector, rmedian_accum_type, (yprev, 0), yv.vector, None, w.movstat_workspace_p)
        return status

def rmedian_size(n):
    size = 0
    acc = gsl_movstat_accum_minmax
    size += 16
    size += acc.size(n)
    return size

def rmedian_init(n, vstate):
    state = _ps(vstate, rmedian_state_t)
    state.minmax_acc = gsl_movstat_accum_minmax
    state.minmax_state = _cptr(vstate, 16)
    state.minmax_acc.init(n, state.minmax_state)
    return 0

def rmedian_insert(x, vstate):
    state = _ps(vstate, rmedian_state_t)
    return state.minmax_acc.insert(x, state.minmax_state)

def rmedian_delete(vstate):
    state = _ps(vstate, rmedian_state_t)
    return state.minmax_acc.delete_oldest(state.minmax_state)

def rmedian_get(params, result, vstate):
    state = _ps(vstate, rmedian_state_t)
    yprev = _pn(params, 8, 0.0)
    xminmax = [0.0] * 2
    state.minmax_acc.get(None, (xminmax, 0), state.minmax_state)
    if yprev[0][yprev[1]] <= xminmax[0]:
        y = xminmax[0]
    elif yprev[0][yprev[1]] <= xminmax[1]:
        y = yprev[0][yprev[1]]
    else:
        y = xminmax[1]
    result[0][result[1]] = y
    yprev[0][yprev[1]] = y
    return 0
rmedian_accum_type = gsl_movstat_accum(rmedian_size, rmedian_init, rmedian_insert, rmedian_delete, rmedian_get)
from .._err import gsl_error
from ..movstat.mmacc import gsl_movstat_accum_minmax
from ..movstat.alloc import gsl_movstat_alloc_with_size, gsl_movstat_free
from ..movstat.apply import gsl_movstat_apply_accum
from ..movstat.fill import gsl_movstat_fill
from ..statistics.median import gsl_stats_median
from ..vector.subvector import gsl_vector_const_subvector, gsl_vector_subvector
from ..vector.vector import gsl_vector_set
