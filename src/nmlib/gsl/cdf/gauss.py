"""Translated from cdf/gauss.c of the GNU Scientific Library 2.9.
Copyright (C) 2002, 2004 Jason H. Stover.
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _floor
_gauss_small_a = [2.2352520354606837, 161.02823106855587, 1067.6894854603709, 18154.98125334356, 0.06568233791820745]
_gauss_small_b = [47.202581904688245, 976.0985517377767, 10260.932208618979, 45507.78933502673]
_gauss_medium_c = [0.39894151208813466, 8.883149794388377, 93.50665613217785, 597.2702763948002, 2494.5375852903726, 6848.190450536283, 11602.65143764735, 9842.714838383978, 1.0765576773720192e-08]
_gauss_medium_d = [22.266688044328117, 235.387901782625, 1519.3775994075547, 6485.558298266761, 18615.571640885097, 34900.95272114598, 38912.00328609327, 19685.429676859992]
_gauss_large_p = [0.215898534057957, 0.12740116116024736, 0.022235277870649807, 0.0014216191932278934, 2.9112874951168793e-05, 0.023073441764940174]
_gauss_large_q = [1.284260096144911, 0.4682382124808651, 0.06598813786892856, 0.0037823963320275824, 7.297515550839662e-05]

def get_del(x, rational):
    xsq = 0.0
    del_ = 0.0
    result = 0.0
    xsq = _floor(x * 16.0) / 16.0
    del_ = (x - xsq) * (x + xsq)
    del_ *= 0.5
    result = _exp(-0.5 * xsq * xsq) * _exp(-1.0 * del_) * rational
    return result

def gauss_small(x):
    result = 0.0
    xsq = x * x
    xnum = _gauss_small_a[4] * xsq
    xden = xsq
    for i in range(3):
        xnum = (xnum + _gauss_small_a[i]) * xsq
        xden = (xden + _gauss_small_b[i]) * xsq
    result = _fdiv(x * (xnum + _gauss_small_a[3]), xden + _gauss_small_b[3])
    return result

def gauss_medium(x):
    temp = 0.0
    result = 0.0
    absx = abs(x)
    xnum = _gauss_medium_c[8] * absx
    xden = absx
    for i in range(7):
        xnum = (xnum + _gauss_medium_c[i]) * absx
        xden = (xden + _gauss_medium_d[i]) * absx
    temp = _fdiv(xnum + _gauss_medium_c[7], xden + _gauss_medium_d[7])
    result = get_del(x, temp)
    return result

def gauss_large(x):
    absx = abs(x)
    xsq = _fdiv(1.0, x * x)
    xnum = _gauss_large_p[5] * xsq
    xden = xsq
    for i in range(4):
        xnum = (xnum + _gauss_large_p[i]) * xsq
        xden = (xden + _gauss_large_q[i]) * xsq
    temp = _fdiv(xsq * (xnum + _gauss_large_p[4]), xden + _gauss_large_q[4])
    temp = (0.3989422804014327 - temp) / absx if absx else _fdiv(0.3989422804014327 - temp, absx)
    result = get_del(x, temp)
    return result

def gsl_cdf_ugaussian_P(x):
    absx = abs(x)
    if absx < 1.1102230246251565e-16:
        result = 0.5
        return result
    elif absx < 0.66291:
        result = 0.5 + gauss_small(x)
        return result
    elif absx < 5.656854249492381:
        result = gauss_medium(x)
        if x > 0.0:
            result = 1.0 - result
        return result
    elif x > 8.572:
        result = 1.0
        return result
    elif x < -37.519:
        result = 0.0
        return result
    else:
        result = gauss_large(x)
        if x > 0.0:
            result = 1.0 - result
    return result

def gsl_cdf_ugaussian_Q(x):
    absx = abs(x)
    if absx < 1.1102230246251565e-16:
        result = 0.5
        return result
    elif absx < 0.66291:
        result = gauss_small(x)
        if x < 0.0:
            result = abs(result) + 0.5
        else:
            result = 0.5 - result
        return result
    elif absx < 5.656854249492381:
        result = gauss_medium(x)
        if x < 0.0:
            result = 1.0 - result
        return result
    elif x > 37.519:
        result = 0.0
        return result
    elif x < -8.572:
        result = 1.0
        return result
    else:
        result = gauss_large(x)
        if x < 0.0:
            result = 1.0 - result
    return result

def gsl_cdf_gaussian_P(x, sigma):
    return gsl_cdf_ugaussian_P(x / sigma if sigma else _fdiv(x, sigma))

def gsl_cdf_gaussian_Q(x, sigma):
    return gsl_cdf_ugaussian_Q(x / sigma if sigma else _fdiv(x, sigma))
