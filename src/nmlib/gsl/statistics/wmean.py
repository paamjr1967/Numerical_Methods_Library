"""Translated from statistics/wmean.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan

def gsl_stats_wmean(w, wstride, data, stride, size):
    w_b, w_o = w or _N
    data_b, data_o = data or _N
    wmean = 0.0
    W = 0.0
    for i in range(size):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            W += wi
            wmean += (data_b[data_o + i * stride] - wmean) * (wi / W if W else _fdiv(wi, W))
    if W == 0.0:
        return _nan
    return wmean
