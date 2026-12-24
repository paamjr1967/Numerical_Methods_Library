"""Translated from histogram/stat2d.c of the GNU Scientific Library 2.9.
Copyright (C) 2002  Achim Gaedke
Author: Achim Gaedke Achim.Gaedke@zpr.uni-koeln.de
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_histogram2d_sum(h):
    n = h.nx * h.ny
    sum = 0.0
    i = 0
    while i < n:
        sum += h.bin[0][h.bin[1] + ((i := (i + 1)) - 1)]
    return sum

def gsl_histogram2d_xmean(h):
    nx = h.nx
    ny = h.ny
    wmean = 0.0
    W = 0.0
    for i in range(nx):
        xi = (h.xrange[0][h.xrange[1] + (i + 1)] + h.xrange[0][h.xrange[1] + i]) / 2.0
        wi = 0.0
        for j in range(ny):
            wij = h.bin[0][h.bin[1] + (i * ny + j)]
            if wij > 0.0:
                wi += wij
        if wi > 0.0:
            W += wi
            wmean += (xi - wmean) * (wi / W if W else _fdiv(wi, W))
    return wmean

def gsl_histogram2d_ymean(h):
    nx = h.nx
    ny = h.ny
    wmean = 0.0
    W = 0.0
    for j in range(ny):
        yj = (h.yrange[0][h.yrange[1] + (j + 1)] + h.yrange[0][h.yrange[1] + j]) / 2.0
        wj = 0.0
        for i in range(nx):
            wij = h.bin[0][h.bin[1] + (i * ny + j)]
            if wij > 0.0:
                wj += wij
        if wj > 0.0:
            W += wj
            wmean += (yj - wmean) * (wj / W if W else _fdiv(wj, W))
    return wmean

def gsl_histogram2d_xvariance(h):
    xmean = gsl_histogram2d_xmean(h)
    nx = h.nx
    ny = h.ny
    wvariance = 0.0
    W = 0.0
    for i in range(nx):
        xi = (h.xrange[0][h.xrange[1] + (i + 1)] + h.xrange[0][h.xrange[1] + i]) / 2.0 - xmean
        wi = 0.0
        for j in range(ny):
            wij = h.bin[0][h.bin[1] + (i * ny + j)]
            if wij > 0.0:
                wi += wij
        if wi > 0.0:
            W += wi
            wvariance += (xi * xi - wvariance) * (wi / W if W else _fdiv(wi, W))
    return wvariance

def gsl_histogram2d_xsigma(h):
    return _sqrt(gsl_histogram2d_xvariance(h))

def gsl_histogram2d_yvariance(h):
    ymean = gsl_histogram2d_ymean(h)
    nx = h.nx
    ny = h.ny
    wvariance = 0.0
    W = 0.0
    for j in range(ny):
        yj = (h.yrange[0][h.yrange[1] + (j + 1)] + h.yrange[0][h.yrange[1] + j]) / 2.0 - ymean
        wj = 0.0
        for i in range(nx):
            wij = h.bin[0][h.bin[1] + (i * ny + j)]
            if wij > 0.0:
                wj += wij
        if wj > 0.0:
            W += wj
            wvariance += (yj * yj - wvariance) * (wj / W if W else _fdiv(wj, W))
    return wvariance

def gsl_histogram2d_ysigma(h):
    return _sqrt(gsl_histogram2d_yvariance(h))

def gsl_histogram2d_cov(h):
    xmean = gsl_histogram2d_xmean(h)
    ymean = gsl_histogram2d_ymean(h)
    nx = h.nx
    ny = h.ny
    wcovariance = 0.0
    W = 0.0
    for j in range(ny):
        for i in range(nx):
            xi = (h.xrange[0][h.xrange[1] + (i + 1)] + h.xrange[0][h.xrange[1] + i]) / 2.0 - xmean
            yj = (h.yrange[0][h.yrange[1] + (j + 1)] + h.yrange[0][h.yrange[1] + j]) / 2.0 - ymean
            wij = h.bin[0][h.bin[1] + (i * ny + j)]
            if wij > 0.0:
                W += wij
                wcovariance += (xi * yj - wcovariance) * (wij / W if W else _fdiv(wij, W))
    return wcovariance
