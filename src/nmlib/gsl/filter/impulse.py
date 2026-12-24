"""Translated from filter/impulse.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._types import gsl_filter_impulse_workspace

def gsl_filter_impulse_alloc(K):
    w = gsl_filter_impulse_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.movstat_workspace_p = gsl_movstat_alloc(K)
    if w.movstat_workspace_p is None:
        gsl_filter_impulse_free(w)
        return None
    return w

def gsl_filter_impulse_free(w):
    if w.movstat_workspace_p is not None:
        gsl_movstat_free(w.movstat_workspace_p)

def gsl_filter_impulse(endtype, scale_type, t, x, y, xmedian, xsigma, noutlier, ioutlier, w):
    n = x.size
    if n != y.size:
        gsl_error('input and output vectors must have same length', 19)
        return 19
    elif xmedian.size != n:
        gsl_error('xmedian vector must match input size', 19)
        return 19
    elif xsigma.size != n:
        gsl_error('xsigma vector must match input size', 19)
        return 19
    elif ioutlier is not None and ioutlier.size != n:
        gsl_error('ioutlier vector must match input size', 19)
        return 19
    elif t < 0.0:
        gsl_error('t must be non-negative', 1)
        return 1
    else:
        scale = 1.0
        if scale_type == 0:
            gsl_movstat_mad(endtype, x, xmedian, xsigma, w.movstat_workspace_p)
        elif scale_type == 1:
            scale = 0.741301109252801
            gsl_movstat_median(endtype, x, xmedian, w.movstat_workspace_p)
            gsl_movstat_qqr(endtype, x, 0.25, xsigma, w.movstat_workspace_p)
        elif scale_type == 2:
            gsl_movstat_median(endtype, x, xmedian, w.movstat_workspace_p)
            gsl_movstat_Sn(endtype, x, xsigma, w.movstat_workspace_p)
        elif scale_type == 3:
            gsl_movstat_median(endtype, x, xmedian, w.movstat_workspace_p)
            gsl_movstat_Qn(endtype, x, xsigma, w.movstat_workspace_p)
        else:
            gsl_error('unknown scale type', 1)
            return 1
        status = filter_impulse(scale, 0.0, t, x, xmedian, y, xsigma, noutlier, ioutlier)
        return status

def filter_impulse(scale, epsilon, t, x, xmedian, y, xsigma, noutlier, ioutlier):
    n = x.size
    if n != y.size:
        gsl_error('input and output vectors must have same length', 19)
        return 19
    elif xmedian.size != n:
        gsl_error('xmedian vector must match input size', 19)
        return 19
    elif xsigma.size != n:
        gsl_error('xsigma vector must match input size', 19)
        return 19
    elif ioutlier is not None and ioutlier.size != n:
        gsl_error('ioutlier vector must match input size', 19)
        return 19
    elif t < 0.0:
        gsl_error('t must be non-negative', 1)
        return 1
    else:
        noutlier[0][noutlier[1]] = 0
        for i in range(n):
            xi = x.data[0][x.data[1] + i * x.stride]
            xmedi = xmedian.data[0][xmedian.data[1] + i * xmedian.stride]
            absdevi = abs(xi - xmedi)
            xsigmai = gsl_vector_ptr(xsigma, i)
            xsigmai[0][xsigmai[1]] *= scale
            if xsigmai[0][xsigmai[1]] >= epsilon and absdevi > t * xsigmai[0][xsigmai[1]]:
                gsl_vector_set(y, i, xmedi)
                noutlier[0][noutlier[1]] += 1
                if ioutlier is not None:
                    gsl_vector_int_set(ioutlier, i, 1)
            else:
                gsl_vector_set(y, i, xi)
                if ioutlier is not None:
                    gsl_vector_int_set(ioutlier, i, 0)
        return 0
from .._err import gsl_error
from ..movstat.movQn import gsl_movstat_Qn
from ..movstat.movSn import gsl_movstat_Sn
from ..movstat.alloc import gsl_movstat_alloc, gsl_movstat_free
from ..movstat.movmad import gsl_movstat_mad
from ..movstat.movmedian import gsl_movstat_median
from ..movstat.movqqr import gsl_movstat_qqr
from ..vector.vector import gsl_vector_get, gsl_vector_int_set, gsl_vector_ptr, gsl_vector_set
