"""Translated from rstat/rquantile.c of the GNU Scientific Library 2.9.
Copyright (C) 2015, 2016, 2017, 2018, 2019, 2020, 2021 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_rstat_quantile_workspace

def gsl_rstat_quantile_alloc(p):
    w = gsl_rstat_quantile_workspace()
    if w is None:
        gsl_error('failed to allocate space for workspace', 8)
        return None
    w.p = p
    gsl_rstat_quantile_reset(w)
    return w

def gsl_rstat_quantile_free(w):
    pass

def gsl_rstat_quantile_reset(w):
    p = w.p
    for i in range(5):
        w.npos[i] = i + 1
    w.np[0] = 1.0
    w.np[1] = 1.0 + 2.0 * p
    w.np[2] = 1.0 + 4.0 * p
    w.np[3] = 3.0 + 2.0 * p
    w.np[4] = 5.0
    w.dnp[0] = 0.0
    w.dnp[1] = 0.5 * p
    w.dnp[2] = p
    w.dnp[3] = 0.5 * (1.0 + p)
    w.dnp[4] = 1.0
    w.n = 0
    return 0

def gsl_rstat_quantile_add(x, w):
    if w.n < 5:
        w.q[w.n] = x
    else:
        k = -1
        if w.n == 5:
            gsl_sort((w.q, 0), 1, w.n)
        if x < w.q[0]:
            w.q[0] = x
            k = 0
        elif x >= w.q[4]:
            w.q[4] = x
            k = 3
        else:
            for i in range(3 + 1):
                if w.q[i] <= x and x < w.q[i + 1]:
                    k = i
                    break
        if k < 0:
            gsl_error('invalid input argument x', 4)
            return 4
        for i in range(k + 1, 4 + 1):
            w.npos[i] += 1
        for i in range(5):
            w.np[i] += w.dnp[i]
        for i in range(1, 3 + 1):
            ni = float(w.npos[i])
            d = w.np[i] - ni
            if d >= 1.0 and w.npos[i + 1] - w.npos[i] > 1 or (d <= -1.0 and w.npos[i - 1] - w.npos[i] < -1):
                dsign = 1 if d > 0.0 else -1
                qp1 = w.q[i + 1]
                qi = w.q[i]
                qm1 = w.q[i - 1]
                np1 = float(w.npos[i + 1])
                nm1 = float(w.npos[i - 1])
                qp = calc_psq(qp1, qi, qm1, float(dsign), np1, ni, nm1)
                if qm1 < qp and qp < qp1:
                    w.q[i] = qp
                else:
                    w.q[i] += _fdiv(dsign * (w.q[i + dsign] - qi), float(w.npos[i + dsign]) - ni)
                w.npos[i] += dsign
    w.n += 1
    return 0

def gsl_rstat_quantile_get(w):
    if w.n > 5:
        return w.q[2]
    else:
        gsl_sort((w.q, 0), 1, w.n)
        return gsl_stats_quantile_from_sorted_data((w.q, 0), 1, w.n, w.p)

def calc_psq(qp1, q, qm1, d, np1, n, nm1):
    outer = _fdiv(d, np1 - nm1)
    inner_left = _fdiv((n - nm1 + d) * (qp1 - q), np1 - n)
    inner_right = _fdiv((np1 - n - d) * (q - qm1), n - nm1)
    return q + outer * (inner_left + inner_right)
from .._err import gsl_error
from ..sort.sortvec import gsl_sort
from ..statistics.quantiles import gsl_stats_quantile_from_sorted_data
