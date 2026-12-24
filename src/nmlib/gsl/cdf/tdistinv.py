"""Translated from cdf/tdistinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2007, 2010 Brian Gough
Copyright (C) 2002 Jason H. Stover.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _inf, _log, _nan, _pow, _ps, _sqrt, _tan

class tdistinv_params(_Struct):
    __slots__ = ('nu', 'lognorm', 't', 'logt')

    def __init__(self, nu=0.0, lognorm=0.0, t=0.0, logt=0.0):
        self.nu = nu
        self.lognorm = lognorm
        self.t = t
        self.logt = logt

    def copy(self):
        return tdistinv_params(self.nu, self.lognorm, self.t, self.logt)

def cdf_invert(fn, params, x0, lo, hi, result):
    x = x0
    gprev = 0.0
    nflat = 0
    if not (x > lo and x < hi):
        if lo > 0.0 and gsl_finite(hi):
            x = 0.5 * lo + 0.5 * hi
        elif gsl_finite(hi):
            x = hi / 1024.0
        else:
            x = 4.0 * lo if lo > 0.0 else 1.0
    for iter in range(300):
        g = [0.0]
        u = [0.0]
        d = [0.0]
        status = fn(x, params, (g, 0), (u, 0), (d, 0))
        if status:
            return status
        nflat = nflat + 1 if g[0] == gprev and abs(g[0]) <= 1.4901161193847656e-08 else 0
        gprev = g[0]
        if abs(g[0]) <= 4.440892098500626e-16 or nflat >= 2:
            result[0][result[1]] = x
            return 0
        if g[0] < 0.0:
            lo = x
        else:
            hi = x
        h = u[0]
        if abs(0.5 * u[0] * d[0]) < 0.5:
            h = _fdiv(u[0], 1.0 - 0.5 * u[0] * d[0])
        if h != 0.0 and abs(h) <= 8.881784197001252e-16 * abs(x):
            result[0][result[1]] = x - h
            return 0
        xn = x - h
        if not (xn > lo and xn < hi) or not gsl_finite(xn):
            if lo > 0.0 and gsl_finite(hi):
                xn = _sqrt(lo) * _sqrt(hi) if hi > 4.0 * lo else 0.5 * lo + 0.5 * hi
            elif gsl_finite(hi):
                xn = hi / 1024.0 if lo == 0.0 else 0.5 * lo + 0.5 * hi
            else:
                xn = 4.0 * (x if x > lo else lo)
            if not (xn > lo and xn < hi):
                result[0][result[1]] = x
                return 0
        if abs(xn - x) <= 8.881784197001252e-16 * abs(xn) or (gsl_finite(hi) and hi - lo <= 8.881784197001252e-16 * hi):
            result[0][result[1]] = xn
            return 0
        x = xn
    result[0][result[1]] = x
    return 11

def inv_cornish_fisher(z, nu):
    a = _fdiv(1.0, nu - 0.5)
    b = _fdiv(48.0, a * a)
    cf1 = z * (3.0 + z * z)
    cf2 = z * (945.0 + z * z * (360.0 + z * z * (63.0 + z * z * 4.0)))
    y = z - (cf1 / b if b else _fdiv(cf1, b)) + _fdiv(cf2, 10.0 * b * b)
    t = (1 if z >= 0.0 else -1) * _sqrt(nu * gsl_sf_expm1(a * y * y))
    return t

def tdistinv_fn(y, vparams, g, u, d):
    p = _ps(vparams, tdistinv_params)
    nu = p.nu
    if y > _sqrt(nu):
        s = _sqrt(nu) / y if y else _fdiv(_sqrt(nu), y)
        log1pyy = 2.0 * _log(_fdiv(y, _sqrt(nu))) + gsl_sf_log1p(s * s)
    else:
        log1pyy = gsl_sf_log1p(y * y / nu if nu else _fdiv(y * y, nu))
    logpdf = p.lognorm - 0.5 * (nu + 1.0) * log1pyy
    r = (gsl_cdf_tdist_Q(y, nu) / p.t if p.t else _fdiv(gsl_cdf_tdist_Q(y, nu), p.t)) - 1.0
    u[0][u[1]] = 0.0 if r == 0.0 else _exp(_log(abs(r)) + p.logt - logpdf)
    if r > 0.0:
        u[0][u[1]] = -u[0][u[1]]
    g[0][g[1]] = -r
    d[0][d[1]] = _fdiv(-(nu + 1.0), y + (nu / y if y else _fdiv(nu, y)))
    return 0

def tdistinv_tail(p, nu, y):
    a = 0.5 * nu
    lnbeta = gsl_sf_lnbeta(a, 0.5)
    loge0 = (_log(2.0 * p) + _log(a) + lnbeta) / a if a else _fdiv(_log(2.0 * p) + _log(a) + lnbeta, a)
    params = tdistinv_params()
    if p == 0.5:
        y[0][y[1]] = 0.0
        return 0
    elif nu == 1.0:
        y[0][y[1]] = _fdiv(1.0, _tan(3.141592653589793 * p)) if p < 0.25 else _tan(3.141592653589793 * (0.5 - p))
        return 0
    elif nu == 2.0:
        y[0][y[1]] = _fdiv(1.0 - 2.0 * p, _sqrt(2.0 * p * (1.0 - p)))
        return 0
    elif loge0 < -666.0:
        y[0][y[1]] = _exp(0.5 * (_log(nu) - loge0))
        return 0
    if nu > 1.0 and _sqrt(3.141592653589793 * nu / 2.0) * p > _pow(0.05, nu / 2.0):
        y0 = inv_cornish_fisher(gsl_cdf_ugaussian_Qinv(p), nu)
    else:
        y0 = _exp(0.5 * (_log(nu) - loge0))
        y0 = _fdiv(y0, _sqrt(1.0 + _fdiv(nu, y0 * y0)))
    params.nu = nu
    params.lognorm = gsl_sf_lngamma(0.5 * (nu + 1.0)) - gsl_sf_lngamma(a) - 0.5 * _log(nu * 3.141592653589793)
    params.t = p
    params.logt = _log(p)
    return cdf_invert(tdistinv_fn, params, y0, 0.0, _inf, y)

def gsl_cdf_tdist_Pinv(P, nu):
    y = [0.0]
    if not (P >= 0.0 and P <= 1.0):
        gsl_error('P must be in range 0 <= P <= 1', 1)
        return _nan
    elif not nu > 0.0:
        gsl_error('nu must be positive', 1)
        return _nan
    elif P == 0.0:
        return -_inf
    elif P == 1.0:
        return _inf
    status = tdistinv_tail(P if P <= 0.5 else 1.0 - P, nu, (y, 0))
    if status:
        gsl_error('inverse failed to converge', 5)
        return _nan
    return -y[0] if P < 0.5 else y[0]

def gsl_cdf_tdist_Qinv(Q, nu):
    y = [0.0]
    if not (Q >= 0.0 and Q <= 1.0):
        gsl_error('Q must be in range 0 <= Q <= 1', 1)
        return _nan
    elif not nu > 0.0:
        gsl_error('nu must be positive', 1)
        return _nan
    elif Q == 0.0:
        return _inf
    elif Q == 1.0:
        return -_inf
    status = tdistinv_tail(Q if Q <= 0.5 else 1.0 - Q, nu, (y, 0))
    if status:
        gsl_error('inverse failed to converge', 5)
        return _nan
    return y[0] if Q <= 0.5 else -y[0]
from ..cdf.tdist import gsl_cdf_tdist_Q
from ..cdf.gaussinv import gsl_cdf_ugaussian_Qinv
from .._err import gsl_error
from ..sys.infnan import gsl_finite
from ..specfunc.exp_.expm1 import gsl_sf_expm1
from ..specfunc.gamma_.lnbeta import gsl_sf_lnbeta
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma
from ..specfunc.log_.log1p import gsl_sf_log1p
