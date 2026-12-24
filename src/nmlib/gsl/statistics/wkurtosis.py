"""Translated from statistics/wkurtosis.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan

def gsl_stats_wkurtosis(w, wstride, data, stride, n):
    wmean = gsl_stats_wmean(w, wstride, data, stride, n)
    wsd = gsl_stats_wsd_m(w, wstride, data, stride, n, wmean)
    return gsl_stats_wkurtosis_m_sd(w, wstride, data, stride, n, wmean, wsd)

def gsl_stats_wkurtosis_m_sd(w, wstride, data, stride, n, wmean, wsd):
    w_b, w_o = w or _N
    data_b, data_o = data or _N
    wavg = 0.0
    W = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            x = (data_b[data_o + i * stride] - wmean) / wsd if wsd else _fdiv(data_b[data_o + i * stride] - wmean, wsd)
            W += wi
            wavg += (x * x * x * x - wavg) * (wi / W if W else _fdiv(wi, W))
    if W == 0.0:
        return _nan
    kurtosis = wavg - 3.0
    return kurtosis
from ..statistics.wmean import gsl_stats_wmean
from ..statistics.wvariance import gsl_stats_wsd_m
