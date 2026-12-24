"""Translated from randist/binomial_tpe.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 2003, 2007 James Theiler, Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _floor, _int, _log, _sqrt

def Stirling(y1):
    y2 = y1 * y1
    s = ((13860.0 - ((462.0 - ((132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2))) / y2 if y2 else _fdiv(132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2)), y2))) / y2 if y2 else _fdiv(462.0 - ((132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2))) / y2 if y2 else _fdiv(132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2)), y2)), y2))) / y1 if y1 else _fdiv(13860.0 - ((462.0 - ((132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2))) / y2 if y2 else _fdiv(132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2)), y2))) / y2 if y2 else _fdiv(462.0 - ((132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2))) / y2 if y2 else _fdiv(132.0 - ((99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2))) / y2 if y2 else _fdiv(99.0 - (140.0 / y2 if y2 else _fdiv(140.0, y2)), y2)), y2)), y2)), y1)) / 166320.0
    return s

def gsl_ran_binomial_tpe(rng, p, n):
    return gsl_ran_binomial(rng, p, n)

class _Goto_Finish(Exception):
    pass

class _Goto_TryAgain(Exception):
    pass

def gsl_ran_binomial(rng, p, n):
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                flipped = 0
                if n == 0:
                    return 0
                if p > 0.5:
                    p = 1.0 - p
                    flipped = 1
                q = 1.0 - p
                s = p / q if q else _fdiv(p, q)
                np = n * p
                if np < 14.0:
                    f0 = _exp(n * gsl_sf_log1p(-p))
                    while True:
                        f = f0
                        u = gsl_rng_uniform(rng)
                        for ix in range(110 + 1):
                            if u < f:
                                raise _Goto_Finish
                            u -= f
                            f *= _fdiv(s * (n - ix & 4294967295), ix + 1)
                        else:
                            ix = max(0, 110 + 1)
                else:
                    _pc2 = 0
                    while True:
                        try:
                            if _pc2 == 0:
                                ffm = np + p
                                m = _int(ffm)
                                fm = float(m)
                                xm = fm + 0.5
                                npq = np * q
                                p1 = _floor(2.195 * _sqrt(npq) - 4.6 * q) + 0.5
                                xl = xm - p1
                                xr = xm + p1
                                c = 0.134 + _fdiv(20.5, 15.3 + fm)
                                p2 = p1 * (1.0 + c + c)
                                al = _fdiv(ffm - xl, ffm - xl * p)
                                lambda_l = al * (1.0 + 0.5 * al)
                                ar = _fdiv(xr - ffm, xr * q)
                                lambda_r = ar * (1.0 + 0.5 * ar)
                                p3 = p2 + (c / lambda_l if lambda_l else _fdiv(c, lambda_l))
                                p4 = p3 + (c / lambda_r if lambda_r else _fdiv(c, lambda_r))
                            if _pc2 <= 1:
                                u = gsl_rng_uniform(rng) * p4
                                v = gsl_rng_uniform(rng)
                                if u <= p1:
                                    ix = _int(xm - p1 * v + u)
                                    raise _Goto_Finish
                                elif u <= p2:
                                    x = xl + ((u - p1) / c if c else _fdiv(u - p1, c))
                                    v = v * c + 1.0 - (abs(x - xm) / p1 if p1 else _fdiv(abs(x - xm), p1))
                                    if v > 1.0 or v <= 0.0:
                                        raise _Goto_TryAgain
                                    ix = _int(x)
                                elif u <= p3:
                                    ix = _int(xl + (_log(v) / lambda_l if lambda_l else _fdiv(_log(v), lambda_l)))
                                    if ix < 0:
                                        raise _Goto_TryAgain
                                    v *= (u - p2) * lambda_l
                                else:
                                    ix = _int(xr - (_log(v) / lambda_r if lambda_r else _fdiv(_log(v), lambda_r)))
                                    if ix > float(n):
                                        raise _Goto_TryAgain
                                    v *= (u - p3) * lambda_r
                                k = abs(ix - m)
                                if k <= 20:
                                    g = (n + 1 & 4294967295) * s
                                    f = 1.0
                                    var = v
                                    if m < ix:
                                        for i in range(m + 1, ix + 1):
                                            f *= (g / i if i else _fdiv(g, i)) - s
                                    elif m > ix:
                                        for i in range(ix + 1, m + 1):
                                            f = _fdiv(f, (g / i if i else _fdiv(g, i)) - s)
                                    accept = f
                                else:
                                    var = _log(v)
                                    if k < npq / 2.0 - 1.0:
                                        amaxp = (k / npq if npq else _fdiv(k, npq)) * (((k * (k / 3.0 + 0.625) + 0.16666666666666666) / npq if npq else _fdiv(k * (k / 3.0 + 0.625) + 0.16666666666666666, npq)) + 0.5)
                                        ynorm = -_fdiv(k * k, 2.0 * npq)
                                        if var < ynorm - amaxp:
                                            raise _Goto_Finish
                                        if var > ynorm + amaxp:
                                            raise _Goto_TryAgain
                                    x1 = ix + 1.0
                                    w1 = (n - ix & 4294967295) + 1.0
                                    f1 = fm + 1.0
                                    z1 = n + 1.0 - fm
                                    accept = xm * _log(f1 / x1 if x1 else _fdiv(f1, x1)) + ((n - m & 4294967295) + 0.5) * _log(z1 / w1 if w1 else _fdiv(z1, w1)) + (ix - m) * _log(_fdiv(w1 * p, x1 * q)) + Stirling(f1) + Stirling(z1) - Stirling(x1) - Stirling(w1)
                                if var <= accept:
                                    raise _Goto_Finish
                                else:
                                    raise _Goto_TryAgain
                            break
                        except _Goto_TryAgain:
                            _pc2 = 1
            if _pc1 <= 1:
                return n - ix & 4294967295 if flipped else ix & 4294967295
            break
        except _Goto_Finish:
            _pc1 = 1
from ..rng.inline import gsl_rng_uniform
from ..specfunc.log_.log1p import gsl_sf_log1p
