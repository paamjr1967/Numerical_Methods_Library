"""Translated from cblas/dznrm2.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _pn, _sqrt

def cblas_dznrm2(N, X, incX):
    scale = 0.0
    ssq = 1.0
    ix = 0
    if N == 0 or incX < 1:
        return 0.0
    for i in range(N):
        x = (_t1 := _pn(X, 8, 0.0))[0][_t1[1] + 2 * ix]
        y = (_t2 := _pn(X, 8, 0.0))[0][_t2[1] + (2 * ix + 1)]
        if x != 0.0:
            ax = abs(x)
            if scale < ax:
                ssq = 1.0 + ssq * (scale / ax if ax else _fdiv(scale, ax)) * (scale / ax if ax else _fdiv(scale, ax))
                scale = ax
            else:
                ssq += (ax / scale if scale else _fdiv(ax, scale)) * (ax / scale if scale else _fdiv(ax, scale))
        if y != 0.0:
            ay = abs(y)
            if scale < ay:
                ssq = 1.0 + ssq * (scale / ay if ay else _fdiv(scale, ay)) * (scale / ay if ay else _fdiv(scale, ay))
                scale = ay
            else:
                ssq += (ay / scale if scale else _fdiv(ay, scale)) * (ay / scale if scale else _fdiv(ay, scale))
        ix += incX
    return scale * _sqrt(ssq)
