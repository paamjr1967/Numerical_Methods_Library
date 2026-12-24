"""Translated from statistics/wabsdev.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan

def gsl_stats_wabsdev(w, wstride, data, stride, n):
    wmean = gsl_stats_wmean(w, wstride, data, stride, n)
    return gsl_stats_wabsdev_m(w, wstride, data, stride, n, wmean)

def gsl_stats_wabsdev_m(w, wstride, data, stride, n, wmean):
    w_b, w_o = w or _N
    data_b, data_o = data or _N
    wabsdev = 0.0
    W = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            delta = abs(data_b[data_o + i * stride] - wmean)
            W += wi
            wabsdev += (delta - wabsdev) * (wi / W if W else _fdiv(wi, W))
    if W == 0.0:
        return _nan
    return wabsdev
from ..statistics.wmean import gsl_stats_wmean
