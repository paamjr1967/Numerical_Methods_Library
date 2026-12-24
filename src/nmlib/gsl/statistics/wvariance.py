"""Translated from statistics/wvariance.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _nan, _sqrt

def compute_wvariance(w, wstride, data, stride, n, wmean):
    w_b, w_o = w or _N
    data_b, data_o = data or _N
    wvariance = 0.0
    W = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            delta = data_b[data_o + i * stride] - wmean
            W += wi
            wvariance += (delta * delta - wvariance) * (wi / W if W else _fdiv(wi, W))
    if W == 0.0:
        return _nan
    return wvariance

def compute_wtss(w, wstride, data, stride, n, wmean):
    w_b, w_o = w or _N
    data_b, data_o = data or _N
    wtss = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            delta = data_b[data_o + i * stride] - wmean
            wtss += wi * delta * delta
    return wtss

def compute_factor(w, wstride, n):
    w_b, w_o = w or _N
    a = 0.0
    b = 0.0
    for i in range(n):
        wi = w_b[w_o + i * wstride]
        if wi > 0.0:
            a += wi
            b += wi * wi
    factor = _fdiv(a * a, a * a - b)
    return factor

def gsl_stats_wvariance_with_fixed_mean(w, wstride, data, stride, n, wmean):
    wvariance = compute_wvariance(w, wstride, data, stride, n, wmean)
    return wvariance

def gsl_stats_wsd_with_fixed_mean(w, wstride, data, stride, n, wmean):
    wvariance = compute_wvariance(w, wstride, data, stride, n, wmean)
    wsd = _sqrt(wvariance)
    return wsd

def gsl_stats_wvariance_m(w, wstride, data, stride, n, wmean):
    variance = compute_wvariance(w, wstride, data, stride, n, wmean)
    scale = compute_factor(w, wstride, n)
    return scale * variance

def gsl_stats_wsd_m(w, wstride, data, stride, n, wmean):
    variance = compute_wvariance(w, wstride, data, stride, n, wmean)
    scale = compute_factor(w, wstride, n)
    wsd = _sqrt(scale * variance)
    return wsd

def gsl_stats_wsd(w, wstride, data, stride, n):
    wmean = gsl_stats_wmean(w, wstride, data, stride, n)
    return gsl_stats_wsd_m(w, wstride, data, stride, n, wmean)

def gsl_stats_wvariance(w, wstride, data, stride, n):
    wmean = gsl_stats_wmean(w, wstride, data, stride, n)
    return gsl_stats_wvariance_m(w, wstride, data, stride, n, wmean)

def gsl_stats_wtss_m(w, wstride, data, stride, n, wmean):
    wtss = compute_wtss(w, wstride, data, stride, n, wmean)
    return wtss

def gsl_stats_wtss(w, wstride, data, stride, n):
    wmean = gsl_stats_wmean(w, wstride, data, stride, n)
    return gsl_stats_wtss_m(w, wstride, data, stride, n, wmean)
from ..statistics.wmean import gsl_stats_wmean
