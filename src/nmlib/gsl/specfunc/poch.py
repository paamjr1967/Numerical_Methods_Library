"""Translated from specfunc/poch.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2009 Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _exp, _fdiv, _floor, _fmod, _inf, _int, _log, _nan, _sin, _tan
from .._types import gsl_sf_result_struct
bern = [0.0, 0.08333333333333333, -0.001388888888888889, 3.306878306878307e-05, -8.267195767195768e-07, 2.08767569878681e-08, -5.284190138687493e-10, 1.3382536530684679e-11, -3.3896802963225827e-13, 8.586062056277845e-15, -2.174868698558062e-16, 5.5090028283602295e-18, -1.3954464685812522e-19, 3.534707039629467e-21, -8.953517427037546e-23, 2.267952452337683e-24, -5.744724395202645e-25, 1.455172475614865e-27, -3.6859949406653103e-29, 9.336734257095045e-31, -2.36502241570063e-32]

def pochrel_smallx(a, x, result):
    SQTBIG = 1.3684286665667226e+153
    ALNEPS = -36.7368005696771
    if x == 0.0:
        return gsl_sf_psi_e(a, result)
    else:
        bp = 1.0 - a - x if a < -0.5 else a
        incr = _int(11.0 - bp if bp < 10.0 else 0.0)
        b = bp + incr
        dexprl = gsl_sf_result_struct()
        var = b + 0.5 * (x - 1.0)
        alnvar = _log(var)
        q = x * alnvar
        poly1 = 0.0
        if var < SQTBIG:
            nterms = _int((-0.5 * ALNEPS / alnvar if alnvar else _fdiv(-0.5 * ALNEPS, alnvar)) + 1.0)
            var2 = (1.0 / var if var else _fdiv(1.0, var)) / var if var else _fdiv(1.0 / var if var else _fdiv(1.0, var), var)
            rho = 0.5 * (x + 1.0)
            term = var2
            gbern = [0.0] * 24
            gbern[1] = 1.0
            gbern[2] = -rho / 12.0
            poly1 = gbern[2] * term
            if nterms > 20:
                result.val = 0.0
                result.err = 0.0
                gsl_error('error', 7)
                return 7
            for k in range(2, nterms + 1):
                gbk = 0.0
                for j in range(1, k + 1):
                    gbk += bern[k - j + 1] * gbern[j]
                gbern[k + 1] = -rho * gbk / k if k else _fdiv(-rho * gbk, k)
                term *= (2 * k - 2 - x) * (2 * k - 1 - x) * var2
                poly1 += gbern[k + 1] * term
        stat_dexprl = gsl_sf_expm1_e(q, dexprl)
        if stat_dexprl != 0:
            result.val = 0.0
            result.err = 0.0
            return stat_dexprl
        dexprl.val = dexprl.val / q if q else _fdiv(dexprl.val, q)
        poly1 *= x - 1.0
        dpoch1 = dexprl.val * (alnvar + q * poly1) + poly1
        for i in range(incr - 1, 0 - 1, -1):
            binv = _fdiv(1.0, bp + i)
            dpoch1 = _fdiv(dpoch1 - binv, 1.0 + x * binv)
        if bp == a:
            result.val = dpoch1
            result.err = 4.440892098500626e-16 * (abs(incr) + 1.0) * abs(result.val)
            return 0
        else:
            sinpxx = _sin(3.141592653589793 * x) / x if x else _fdiv(_sin(3.141592653589793 * x), x)
            sinpx2 = _sin(1.5707963267948966 * x)
            t1 = _fdiv(sinpxx, _tan(3.141592653589793 * b))
            t2 = 2.0 * sinpx2 * (sinpx2 / x if x else _fdiv(sinpx2, x))
            trig = t1 - t2
            result.val = dpoch1 * (1.0 + x * trig) + trig
            result.err = (abs(dpoch1 * x) + 1.0) * 2.220446049250313e-16 * (abs(t1) + abs(t2))
            result.err += 4.440892098500626e-16 * (abs(incr) + 1.0) * abs(result.val)
            return 0

def lnpoch_pos(a, x, result):
    absx = abs(x)
    if absx > 0.1 * a or absx * _log(a if a > 2.0 else 2.0) > 0.1:
        if a < 171.0 and a + x < 171.0:
            g1 = gsl_sf_result_struct()
            g2 = gsl_sf_result_struct()
            gsl_sf_gammainv_e(a, g1)
            gsl_sf_gammainv_e(a + x, g2)
            result.val = -_log(g2.val / g1.val if g1.val else _fdiv(g2.val, g1.val))
            result.err = _fdiv(g1.err, abs(g1.val)) + _fdiv(g2.err, abs(g2.val))
            result.err += 4.440892098500626e-16 * abs(result.val)
            return 0
        else:
            lg1 = gsl_sf_result_struct()
            lg2 = gsl_sf_result_struct()
            stat_1 = gsl_sf_lngamma_e(a, lg1)
            stat_2 = gsl_sf_lngamma_e(a + x, lg2)
            result.val = lg2.val - lg1.val
            result.err = lg2.err + lg1.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_1 if stat_1 != 0 else stat_2 if stat_2 != 0 else 0
    elif absx < 0.1 * a and a > 15.0:
        eps = x / a if a else _fdiv(x, a)
        den = 1.0 + eps
        d3 = den * den * den
        d5 = d3 * den * den
        d7 = d5 * den * den
        c1 = -eps / den if den else _fdiv(-eps, den)
        c3 = -eps * (3.0 + eps * (3.0 + eps)) / d3 if d3 else _fdiv(-eps * (3.0 + eps * (3.0 + eps)), d3)
        c5 = -eps * (5.0 + eps * (10.0 + eps * (10.0 + eps * (5.0 + eps)))) / d5 if d5 else _fdiv(-eps * (5.0 + eps * (10.0 + eps * (10.0 + eps * (5.0 + eps)))), d5)
        c7 = -eps * (7.0 + eps * (21.0 + eps * (35.0 + eps * (35.0 + eps * (21.0 + eps * (7.0 + eps)))))) / d7 if d7 else _fdiv(-eps * (7.0 + eps * (21.0 + eps * (35.0 + eps * (35.0 + eps * (21.0 + eps * (7.0 + eps)))))), d7)
        p8 = gsl_sf_pow_int(1.0 + eps, 8)
        c8 = (1.0 / p8 if p8 else _fdiv(1.0, p8)) - 1.0
        c9 = _fdiv(1.0, p8 * (1.0 + eps)) - 1.0
        a4 = a * a * a * a
        a6 = a4 * a * a
        ser_1 = c1 + _fdiv(c3, 30.0 * a * a) + _fdiv(c5, 105.0 * a4) + _fdiv(c7, 140.0 * a6)
        ser_2 = _fdiv(c8, 99.0 * a6 * a * a) - _fdiv(0.0019175269175269176 * c9, a6 * a4)
        ser = _fdiv(ser_1 + ser_2, 12.0 * a)
        term1 = x * _log(a / 2.718281828459045)
        ln_1peps = gsl_sf_result_struct()
        gsl_sf_log1p_e(eps, ln_1peps)
        term2 = (x + a - 0.5) * ln_1peps.val
        result.val = term1 + term2 + ser
        result.err = 2.220446049250313e-16 * abs(term1)
        result.err += abs((x + a - 0.5) * ln_1peps.err)
        result.err += abs(ln_1peps.val) * 2.220446049250313e-16 * (abs(x) + abs(a) + 0.5)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        poch_rel = gsl_sf_result_struct()
        stat_p = pochrel_smallx(a, x, poch_rel)
        eps = x * poch_rel.val
        stat_e = gsl_sf_log1p_e(eps, result)
        result.err = 2.0 * abs(_fdiv(x * poch_rel.err, 1.0 + eps))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_e if stat_e != 0 else stat_p if stat_p != 0 else 0

def gsl_sf_lnpoch_e(a, x, result):
    if a <= 0.0 or a + x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        return lnpoch_pos(a, x, result)

def gsl_sf_lnpoch_sgn_e(a, x, result, sgn):
    if x == 0.0:
        sgn[0][sgn[1]] = 1.0
        result.val = 0.0
        result.err = 0.0
        return 0
    elif a > 0.0 and a + x > 0.0:
        sgn[0][sgn[1]] = 1.0
        return lnpoch_pos(a, x, result)
    elif a <= 0.0 and a == _floor(a):
        if a + x < 0.0 and x == _floor(x):
            result_pos = gsl_sf_result_struct()
            stat = lnpoch_pos(-a, -x, result_pos)
            f = _log(_fdiv(a, a + x))
            s = float(1 if _fmod(x, 2.0) == 0.0 else -1)
            result.val = f - result_pos.val
            result.err = result_pos.err + 4.440892098500626e-16 * f
            sgn[0][sgn[1]] = s
            return stat
        elif a + x == 0.0:
            stat = gsl_sf_lngamma_sgn_e(-a + 1.0, result, sgn)
            s = float(1 if _fmod(-a, 2.0) == 0.0 else -1)
            sgn[0][sgn[1]] *= s
            return stat
        else:
            result.val = -_inf
            result.err = 0.0
            sgn[0][sgn[1]] = 1.0
            return 0
    elif a < 0.0 and a + x < 0.0:
        sin_1 = _sin(3.141592653589793 * (1.0 - a))
        sin_2 = _sin(3.141592653589793 * (1.0 - a - x))
        if sin_1 == 0.0 or sin_2 == 0.0:
            sgn[0][sgn[1]] = 0.0
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        else:
            lnp_pos = gsl_sf_result_struct()
            stat_pp = lnpoch_pos(1.0 - a, -x, lnp_pos)
            lnterm = _log(abs(sin_1 / sin_2 if sin_2 else _fdiv(sin_1, sin_2)))
            result.val = lnterm - lnp_pos.val
            result.err = lnp_pos.err
            result.err += 4.440892098500626e-16 * (abs(1.0 - a) + abs(1.0 - a - x)) * abs(lnterm)
            result.err += 4.440892098500626e-16 * abs(result.val)
            sgn[0][sgn[1]] = float(1 if sin_1 * sin_2 >= 0.0 else -1)
            return stat_pp
    else:
        lg_apn = gsl_sf_result_struct()
        lg_a = gsl_sf_result_struct()
        s_apn = [0.0]
        s_a = [0.0]
        stat_apn = gsl_sf_lngamma_sgn_e(a + x, lg_apn, (s_apn, 0))
        stat_a = gsl_sf_lngamma_sgn_e(a, lg_a, (s_a, 0))
        if stat_apn == 0 and stat_a == 0:
            result.val = lg_apn.val - lg_a.val
            result.err = lg_apn.err + lg_a.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            sgn[0][sgn[1]] = s_a[0] * s_apn[0]
            return 0
        elif stat_apn == 1 or stat_a == 1:
            sgn[0][sgn[1]] = 0.0
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        else:
            result.val = 0.0
            result.err = 0.0
            sgn[0][sgn[1]] = 0.0
            return -1

def gsl_sf_poch_e(a, x, result):
    if x == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    else:
        lnpoch = gsl_sf_result_struct()
        sgn = [0.0]
        stat_lnpoch = gsl_sf_lnpoch_sgn_e(a, x, lnpoch, (sgn, 0))
        if lnpoch.val == -_inf:
            result.val = 0.0
            result.err = 0.0
            return stat_lnpoch
        else:
            stat_exp = gsl_sf_exp_err_e(lnpoch.val, lnpoch.err, result)
            result.val *= sgn[0]
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_exp if stat_exp != 0 else stat_lnpoch if stat_lnpoch != 0 else 0

def gsl_sf_pochrel_e(a, x, result):
    absx = abs(x)
    absa = abs(a)
    if absx > 0.1 * absa or absx * _log(absa if absa > 2.0 else 2.0) > 0.1:
        lnpoch = gsl_sf_result_struct()
        sgn = [0.0]
        stat_poch = gsl_sf_lnpoch_sgn_e(a, x, lnpoch, (sgn, 0))
        if lnpoch.val > 709.782712893384:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        else:
            el = _exp(lnpoch.val)
            result.val = (sgn[0] * el - 1.0) / x if x else _fdiv(sgn[0] * el - 1.0, x)
            result.err = abs(result.val) * (lnpoch.err + 4.440892098500626e-16)
            result.err += _fdiv(4.440892098500626e-16 * (abs(sgn[0] * el) + 1.0), abs(x))
            return stat_poch
    else:
        return pochrel_smallx(a, x, result)

def gsl_sf_lnpoch(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_lnpoch_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_lnpoch_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_poch(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_poch_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_poch_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_pochrel(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_pochrel_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_pochrel_e(a, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.exp_.expm1 import gsl_sf_expm1_e
from ..specfunc.gamma_.gamma import gsl_sf_gammainv_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e, gsl_sf_lngamma_sgn_e
from ..specfunc.log_.log1p import gsl_sf_log1p_e
from ..specfunc.pow_int import gsl_sf_pow_int
from ..specfunc.gamma_.psi import gsl_sf_psi_e
