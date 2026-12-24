"""Translated from specfunc/gamma.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Field, _fdiv, _inf, _nan
from .._types import gsl_sf_result_struct
lanczos_7_c = [0.9999999999998099, 676.5203681218851, -1259.1392167224028, 771.3234287776531, -176.6150291621406, 12.507343278686905, -0.13857109526572012, 9.984369578019572e-06, 1.5056327351493116e-07]

def lngamma_lanczos_complex(zr, zi, yr, yi):
    log1_r = gsl_sf_result_struct()
    log1_i = gsl_sf_result_struct()
    logAg_r = gsl_sf_result_struct()
    logAg_i = gsl_sf_result_struct()
    zr -= 1.0
    Ag_r = lanczos_7_c[0]
    Ag_i = 0.0
    for k in range(1, 8 + 1):
        R = zr + k
        I = zi
        a = _fdiv(lanczos_7_c[k], R * R + I * I)
        Ag_r += a * R
        Ag_i -= a * I
    gsl_sf_complex_log_e(zr + 7.5, zi, log1_r, log1_i)
    gsl_sf_complex_log_e(Ag_r, Ag_i, logAg_r, logAg_i)
    yr.val = (zr + 0.5) * log1_r.val - zi * log1_i.val - (zr + 7.5) + 0.9189385332046728 + logAg_r.val
    yi.val = zi * log1_r.val + (zr + 0.5) * log1_i.val - zi + logAg_i.val
    yr.err = 8.881784197001252e-16 * abs(yr.val)
    yi.err = 8.881784197001252e-16 * abs(yi.val)
    yi_tmp_val = yi.val
    yi_tmp_err = yi.err
    gsl_sf_angle_restrict_symm_err_e(yi_tmp_val, yi)
    yi.err += yi_tmp_err
    return 0

def gsl_sf_lngamma_complex_e(zr, zi, lnr, arg):
    if zr <= 0.5:
        x = 1.0 - zr
        y = -zi
        a = gsl_sf_result_struct()
        b = gsl_sf_result_struct()
        lnsin_r = gsl_sf_result_struct()
        lnsin_i = gsl_sf_result_struct()
        stat_l = lngamma_lanczos_complex(x, y, a, b)
        stat_s = gsl_sf_complex_logsin_e(3.141592653589793 * zr, 3.141592653589793 * zi, lnsin_r, lnsin_i)
        if stat_s == 0:
            lnr.val = 1.1447298858494002 - lnsin_r.val - a.val
            lnr.err = lnsin_r.err + a.err + 4.440892098500626e-16 * abs(lnr.val)
            arg.val = -lnsin_i.val - b.val
            arg.err = lnsin_i.err + b.err + 4.440892098500626e-16 * abs(arg.val)
            stat_r = gsl_sf_angle_restrict_symm_e((_Field(arg, 'val'), 0))
            return stat_r if stat_r != 0 else stat_l if stat_l != 0 else 0
        else:
            lnr.val = _nan
            lnr.err = _nan
            arg.val = _nan
            arg.err = _nan
            gsl_error('domain error', 1)
            return 1
    else:
        return lngamma_lanczos_complex(zr, zi, lnr, arg)

def gsl_sf_lnchoose_e(n, m, result):
    if m > n:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif m == n or m == 0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        nf = gsl_sf_result_struct()
        mf = gsl_sf_result_struct()
        nmmf = gsl_sf_result_struct()
        if m * 2 & 4294967295 > n:
            m = n - m & 4294967295
        gsl_sf_lnfact_e(n, nf)
        gsl_sf_lnfact_e(m, mf)
        gsl_sf_lnfact_e(n - m & 4294967295, nmmf)
        result.val = nf.val - mf.val - nmmf.val
        result.err = nf.err + mf.err + nmmf.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_choose_e(n, m, result):
    if m > n:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif m == n or m == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n <= 170:
        result.val = _fdiv(_fdiv(gsl_sf_fact(n), gsl_sf_fact(m)), gsl_sf_fact(n - m & 4294967295))
        result.err = 1.3322676295501878e-15 * abs(result.val)
        return 0
    else:
        if m * 2 & 4294967295 < n:
            m = n - m & 4294967295
        if n - m & 4294967295 < 64:
            prod = 1.0
            k = n
            while k >= m + 1 & 4294967295:
                tk = _fdiv(float(k), float(k - m & 4294967295))
                if tk > (1.7976931348623157e+308 / prod if prod else _fdiv(1.7976931348623157e+308, prod)):
                    result.val = _inf
                    result.err = _inf
                    gsl_error('overflow', 16)
                    return 16
                prod *= tk
                k = k - 1 & 4294967295
            result.val = prod
            result.err = 4.440892098500626e-16 * prod * abs(float(n - m & 4294967295))
            return 0
        else:
            lc = gsl_sf_result_struct()
            stat_lc = gsl_sf_lnchoose_e(n, m, lc)
            stat_e = gsl_sf_exp_err_e(lc.val, lc.err, result)
            return stat_lc if stat_lc != 0 else stat_e if stat_e != 0 else 0

def gsl_sf_choose(n, m):
    result = gsl_sf_result_struct()
    status = gsl_sf_choose_e(n, m, result)
    if status != 0:
        gsl_error('gsl_sf_choose_e(n, m, &result)', status)
        return result.val
    return result.val

def gsl_sf_lnchoose(n, m):
    result = gsl_sf_result_struct()
    status = gsl_sf_lnchoose_e(n, m, result)
    if status != 0:
        gsl_error('gsl_sf_lnchoose_e(n, m, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.trig import gsl_sf_angle_restrict_symm_e, gsl_sf_angle_restrict_symm_err_e, gsl_sf_complex_logsin_e
from ..specfunc.log import gsl_sf_complex_log_e
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.gamma_.gamma import gsl_sf_fact, gsl_sf_lnfact_e
