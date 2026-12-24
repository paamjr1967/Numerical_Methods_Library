"""Translated from specfunc/elljac.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _cos, _cosh, _fdiv, _sin, _sqrt, _tanh

def gsl_sf_elljac_e(u, m, sn, cn, dn):
    if abs(m) > 1.0:
        sn[0][sn[1]] = 0.0
        cn[0][cn[1]] = 0.0
        dn[0][dn[1]] = 0.0
        gsl_error('|m| > 1.0', 1)
        return 1
    elif abs(m) < 4.440892098500626e-16:
        sn[0][sn[1]] = _sin(u)
        cn[0][cn[1]] = _cos(u)
        dn[0][dn[1]] = 1.0
        return 0
    elif abs(m - 1.0) < 4.440892098500626e-16:
        sn[0][sn[1]] = _tanh(u)
        cn[0][cn[1]] = _fdiv(1.0, _cosh(u))
        dn[0][dn[1]] = cn[0][cn[1]]
        return 0
    else:
        status = 0
        N = 16
        mu = [0.0] * 16
        nu = [0.0] * 16
        c = [0.0] * 16
        d = [0.0] * 16
        n = 0
        mu[0] = 1.0
        nu[0] = _sqrt(1.0 - m)
        while abs(mu[n] - nu[n]) > 8.881784197001252e-16 * abs(mu[n] + nu[n]):
            mu[n + 1] = 0.5 * (mu[n] + nu[n])
            nu[n + 1] = _sqrt(mu[n] * nu[n])
            n += 1
            if n >= N - 1:
                status = 11
                break
        sin_umu = _sin(u * mu[n])
        cos_umu = _cos(u * mu[n])
        if abs(sin_umu) < abs(cos_umu):
            t = sin_umu / cos_umu if cos_umu else _fdiv(sin_umu, cos_umu)
            c[n] = mu[n] * t
            d[n] = 1.0
            while n > 0:
                n -= 1
                c[n] = d[n + 1] * c[n + 1]
                r = _fdiv(c[n + 1] * c[n + 1], mu[n + 1])
                d[n] = _fdiv(r + nu[n], r + mu[n])
            dn[0][dn[1]] = _sqrt(1.0 - m) / d[n] if d[n] else _fdiv(_sqrt(1.0 - m), d[n])
            cn[0][cn[1]] = _fdiv(dn[0][dn[1]] * (1 if cos_umu >= 0.0 else -1), gsl_hypot(1.0, c[n]))
            sn[0][sn[1]] = _fdiv(cn[0][cn[1]] * c[n], _sqrt(1.0 - m))
        else:
            t = cos_umu / sin_umu if sin_umu else _fdiv(cos_umu, sin_umu)
            c[n] = mu[n] * t
            d[n] = 1.0
            while n > 0:
                n -= 1
                c[n] = d[n + 1] * c[n + 1]
                r = _fdiv(c[n + 1] * c[n + 1], mu[n + 1])
                d[n] = _fdiv(r + nu[n], r + mu[n])
            dn[0][dn[1]] = d[n]
            sn[0][sn[1]] = _fdiv(1 if sin_umu >= 0.0 else -1, gsl_hypot(1.0, c[n]))
            cn[0][cn[1]] = c[n] * sn[0][sn[1]]
        return status
from .._err import gsl_error
from ..sys.hypot import gsl_hypot
