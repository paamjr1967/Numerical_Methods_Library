"""Translated from integration/qk.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _idiv, _imod, _pow

def rescale_error(err, result_abs, result_asc):
    err = abs(err)
    if result_asc != 0.0 and err != 0.0:
        scale = _pow(200.0 * err / result_asc if result_asc else _fdiv(200.0 * err, result_asc), 1.5)
        if scale < 1.0:
            err = result_asc * scale
        else:
            err = result_asc
    if result_abs > 2.0041683600089728e-294:
        min_err = 1.1102230246251565e-14 * result_abs
        if min_err > err:
            err = min_err
    return err

def gsl_integration_qk(n, xgk, wg, wgk, fv1, fv2, f, a, b, result, abserr, resabs, resasc):
    xgk_b, xgk_o = xgk or _N
    wg_b, wg_o = wg or _N
    wgk_b, wgk_o = wgk or _N
    fv1_b, fv1_o = fv1 or _N
    fv2_b, fv2_o = fv2 or _N
    center = 0.5 * (a + b)
    half_length = 0.5 * (b - a)
    abs_half_length = abs(half_length)
    f_center = f.function(center, f.params)
    result_gauss = 0.0
    result_kronrod = f_center * wgk_b[wgk_o + (n - 1)]
    result_abs = abs(result_kronrod)
    result_asc = 0.0
    mean = 0.0
    err = 0.0
    if _imod(n, 2) == 0:
        result_gauss = f_center * wg_b[wg_o + (_idiv(n, 2) - 1)]
    for j in range(_idiv(n - 1, 2)):
        jtw = j * 2 + 1
        abscissa = half_length * xgk_b[xgk_o + jtw]
        fval1 = f.function(center - abscissa, f.params)
        fval2 = f.function(center + abscissa, f.params)
        fsum = fval1 + fval2
        fv1_b[fv1_o + jtw] = fval1
        fv2_b[fv2_o + jtw] = fval2
        result_gauss += wg_b[wg_o + j] * fsum
        result_kronrod += wgk_b[wgk_o + jtw] * fsum
        result_abs += wgk_b[wgk_o + jtw] * (abs(fval1) + abs(fval2))
    for j in range(_idiv(n, 2)):
        jtwm1 = j * 2
        abscissa = half_length * xgk_b[xgk_o + jtwm1]
        fval1 = f.function(center - abscissa, f.params)
        fval2 = f.function(center + abscissa, f.params)
        fv1_b[fv1_o + jtwm1] = fval1
        fv2_b[fv2_o + jtwm1] = fval2
        result_kronrod += wgk_b[wgk_o + jtwm1] * (fval1 + fval2)
        result_abs += wgk_b[wgk_o + jtwm1] * (abs(fval1) + abs(fval2))
    mean = result_kronrod * 0.5
    result_asc = wgk_b[wgk_o + (n - 1)] * abs(f_center - mean)
    for j in range(n - 1):
        result_asc += wgk_b[wgk_o + j] * (abs(fv1_b[fv1_o + j] - mean) + abs(fv2_b[fv2_o + j] - mean))
    err = (result_kronrod - result_gauss) * half_length
    result_kronrod *= half_length
    result_abs *= abs_half_length
    result_asc *= abs_half_length
    result[0][result[1]] = result_kronrod
    resabs[0][resabs[1]] = result_abs
    resasc[0][resasc[1]] = result_asc
    abserr[0][abserr[1]] = rescale_error(err, result_abs, result_asc)
