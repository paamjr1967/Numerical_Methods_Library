"""Translated from specfunc/legendre_H3d.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cosh, _exp, _fdiv, _hypot, _inf, _log, _nan, _sinh, _sqrt, _tanh
from .._types import gsl_sf_result_struct

def legendre_H3d_lnnorm(ell, lambda_, result):
    abs_lam = abs(lambda_)
    if abs_lam == 0.0:
        result[0][result[1]] = 0.0
        gsl_error('error', 1)
        return 1
    elif lambda_ > (ell + 1.0) / 6.055454452393343e-06:
        rat = (ell + 1.0) / lambda_ if lambda_ else _fdiv(ell + 1.0, lambda_)
        ln_lam2ell2 = 2.0 * _log(lambda_) + _log(1.0 + rat * rat)
        lg_corrected = -2.0 * (ell + 1.0) + 1.1447298858494002 + (ell + 0.5) * ln_lam2ell2 + _fdiv(1.0, 288.0 * lambda_ * lambda_)
        angle_terms = lambda_ * 2.0 * rat * (1.0 - rat * rat / 3.0)
        result[0][result[1]] = _log(abs_lam) + lg_corrected + angle_terms - 1.1447298858494002
        return 0
    else:
        lg_r = gsl_sf_result_struct()
        lg_theta = gsl_sf_result_struct()
        ln_sinh = gsl_sf_result_struct()
        gsl_sf_lngamma_complex_e(ell + 1.0, lambda_, lg_r, lg_theta)
        gsl_sf_lnsinh_e(3.141592653589793 * abs_lam, ln_sinh)
        result[0][result[1]] = _log(abs_lam) + ln_sinh.val + 2.0 * lg_r.val - 1.1447298858494002
        return 0

def legendre_H3d_series(ell, lambda_, eta, result):
    nmax = 5000
    shheta = _sinh(0.5 * eta)
    ln_zp1 = 0.6931471805599453 + _log(1.0 + shheta * shheta)
    ln_zm1 = 0.6931471805599453 + 2.0 * _log(shheta)
    zeta = -shheta * shheta
    lg_lp32 = gsl_sf_result_struct()
    term = 1.0
    sum = 1.0
    sum_err = 0.0
    lnsheta = gsl_sf_result_struct()
    lnN = [0.0]
    gsl_sf_lngamma_e(ell + 1.5, lg_lp32)
    gsl_sf_lnsinh_e(eta, lnsheta)
    legendre_H3d_lnnorm(ell, lambda_, (lnN, 0))
    lnprepow = 0.5 * (ell + 0.5) * (ln_zm1 - ln_zp1)
    lnpre_val = lnprepow + 0.5 * (lnN[0] + 1.1447298858494002 - 0.6931471805599453 - lnsheta.val) - lg_lp32.val - _log(abs(lambda_))
    lnpre_err = lnsheta.err + lg_lp32.err + 2.220446049250313e-16 * abs(lnpre_val)
    lnpre_err += 4.440892098500626e-16 * (abs(lnN[0]) + 1.1447298858494002 + 0.6931471805599453)
    lnpre_err += 4.440892098500626e-16 * (0.5 * (ell + 0.5) * (abs(ln_zm1) + abs(ln_zp1)))
    for n in range(1, nmax):
        aR = n - 0.5
        term *= _fdiv((aR * aR + lambda_ * lambda_) * zeta, ell + n + 0.5) / n if n else _fdiv(_fdiv((aR * aR + lambda_ * lambda_) * zeta, ell + n + 0.5), n)
        sum += term
        sum_err += 4.440892098500626e-16 * abs(term)
        if abs(term / sum if sum else _fdiv(term, sum)) < 4.440892098500626e-16:
            break
    else:
        n = max(1, nmax)
    stat_e = gsl_sf_exp_mult_err_e(lnpre_val, lnpre_err, sum, abs(term) + sum_err, result)
    return stat_e if stat_e != 0 else (11 if n == nmax else 0) if (11 if n == nmax else 0) != 0 else 0

def legendre_H3d_CF1_ser(ell, lambda_, coth_eta, result):
    pre = _fdiv(_hypot(lambda_, ell + 1.0), (2.0 * ell + 3.0) * coth_eta)
    maxk = 20000
    tk = 1.0
    sum = 1.0
    rhok = 0.0
    sum_err = 0.0
    for k in range(1, maxk):
        tlk = 2.0 * ell + 1.0 + 2.0 * k
        l1k = ell + 1.0 + k
        ak = _fdiv(-(lambda_ * lambda_ + l1k * l1k), tlk * (tlk + 2.0) * coth_eta * coth_eta)
        rhok = _fdiv(-ak * (1.0 + rhok), 1.0 + ak * (1.0 + rhok))
        tk *= rhok
        sum += tk
        sum_err += 4.440892098500626e-16 * k * abs(tk)
        if abs(tk / sum if sum else _fdiv(tk, sum)) < 2.220446049250313e-16:
            break
    else:
        k = max(1, maxk)
    result.val = pre * sum
    result.err = abs(pre * tk)
    result.err += abs(pre * sum_err)
    result.err += 8.881784197001252e-16 * abs(result.val)
    if k >= maxk:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_legendre_H3d_0_e(lambda_, eta, result):
    if eta < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif eta == 0.0 or lambda_ == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    else:
        lam_eta = lambda_ * eta
        s = gsl_sf_result_struct()
        gsl_sf_sin_err_e(lam_eta, 4.440892098500626e-16 * abs(lam_eta), s)
        if eta > 18.021826694558577:
            f = (2.0 / lambda_ if lambda_ else _fdiv(2.0, lambda_)) * _exp(-eta)
            result.val = f * s.val
            result.err = abs(f * s.val) * (abs(eta) + 1.0) * 2.220446049250313e-16
            result.err += abs(f) * s.err
            result.err += 4.440892098500626e-16 * abs(result.val)
        else:
            f = _fdiv(1.0, lambda_ * _sinh(eta))
            result.val = f * s.val
            result.err = abs(f * s.val) * (abs(eta) + 1.0) * 2.220446049250313e-16
            result.err += abs(f) * s.err
            result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_legendre_H3d_1_e(lambda_, eta, result):
    xi = abs(eta * lambda_)
    lsq = lambda_ * lambda_
    lsqp1 = lsq + 1.0
    if eta < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif eta == 0.0 or lambda_ == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif xi < 0.000740095979741405 and eta < 0.000740095979741405:
        etasq = eta * eta
        xisq = xi * xi
        term1 = (etasq + xisq) / 3.0
        term2 = -(2.0 * etasq * etasq + 5.0 * etasq * xisq + 3.0 * xisq * xisq) / 90.0
        sinh_term = 1.0 - eta * eta / 6.0 * (1.0 - 0.11666666666666667 * eta * eta)
        pre = _fdiv(sinh_term, _sqrt(lsqp1)) / eta if eta else _fdiv(_fdiv(sinh_term, _sqrt(lsqp1)), eta)
        result.val = pre * (term1 + term2)
        result.err = pre * 2.220446049250313e-16 * (abs(term1) + abs(term2))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        if xi < 0.000740095979741405:
            sin_term = 1.0 - xi * xi / 6.0 * (1.0 - xi * xi / 20.0)
            cos_term = 1.0 - 0.5 * xi * xi * (1.0 - xi * xi / 12.0)
            sin_term_err = 2.220446049250313e-16
            cos_term_err = 2.220446049250313e-16
        else:
            sin_xi_result = gsl_sf_result_struct()
            cos_xi_result = gsl_sf_result_struct()
            gsl_sf_sin_e(xi, sin_xi_result)
            gsl_sf_cos_e(xi, cos_xi_result)
            sin_term = sin_xi_result.val / xi if xi else _fdiv(sin_xi_result.val, xi)
            cos_term = cos_xi_result.val
            sin_term_err = _fdiv(sin_xi_result.err, abs(xi))
            cos_term_err = cos_xi_result.err
        if eta < 0.000740095979741405:
            coth_term = 1.0 + eta * eta / 3.0 * (1.0 - eta * eta / 15.0)
            sinh_term = 1.0 - eta * eta / 6.0 * (1.0 - 0.11666666666666667 * eta * eta)
        else:
            coth_term = _fdiv(eta, _tanh(eta))
            sinh_term = _fdiv(eta, _sinh(eta))
        t1 = _sqrt(lsqp1) * eta
        pre_val = sinh_term / t1 if t1 else _fdiv(sinh_term, t1)
        pre_err = 4.440892098500626e-16 * abs(pre_val)
        term1 = sin_term * coth_term
        term2 = cos_term
        result.val = pre_val * (term1 - term2)
        result.err = pre_err * abs(term1 - term2)
        result.err += pre_val * (sin_term_err * coth_term + cos_term_err)
        result.err += pre_val * abs(term1 - term2) * (abs(eta) + 1.0) * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0

def gsl_sf_legendre_H3d_e(ell, lambda_, eta, result):
    abs_lam = abs(lambda_)
    lsq = abs_lam * abs_lam
    xi = abs_lam * eta
    cosh_eta = _cosh(eta)
    if eta < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif eta > 709.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif ell == 0:
        return gsl_sf_legendre_H3d_0_e(lambda_, eta, result)
    elif ell == 1:
        return gsl_sf_legendre_H3d_1_e(lambda_, eta, result)
    elif eta == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif xi < 1.0:
        return legendre_H3d_series(ell, lambda_, eta, result)
    elif _fdiv(_fdiv(ell * ell + lsq, _sqrt(1.0 + lsq)), cosh_eta * cosh_eta) < 3.0277272261966713e-05:
        P = gsl_sf_result_struct()
        lm = [0.0]
        stat_P = gsl_sf_conicalP_large_x_e(-ell - 0.5, lambda_, cosh_eta, P, (lm, 0))
        if P.val == 0.0:
            result.val = 0.0
            result.err = 0.0
            return stat_P
        else:
            lnN = [0.0]
            lnsh = gsl_sf_result_struct()
            gsl_sf_lnsinh_e(eta, lnsh)
            legendre_H3d_lnnorm(ell, lambda_, (lnN, 0))
            ln_abslam = _log(abs_lam)
            lnpre_val = 0.5 * (1.1447298858494002 + lnN[0] - 0.6931471805599453 - lnsh.val) - ln_abslam
            lnpre_err = lnsh.err
            lnpre_err += 4.440892098500626e-16 * (0.5 * (1.8378770664093453 + abs(lnN[0])) + abs(ln_abslam))
            lnpre_err += 4.440892098500626e-16 * abs(lnpre_val)
            stat_e = gsl_sf_exp_mult_err_e(lnpre_val + lm[0], lnpre_err, P.val, P.err, result)
            return stat_e if stat_e != 0 else stat_P if stat_P != 0 else 0
    elif abs_lam > 1000.0 * ell * ell:
        P = gsl_sf_result_struct()
        lm = [0.0]
        stat_P = gsl_sf_conicalP_xgt1_neg_mu_largetau_e(ell + 0.5, lambda_, cosh_eta, eta, P, (lm, 0))
        if P.val == 0.0:
            result.val = 0.0
            result.err = 0.0
            return stat_P
        else:
            lnN = [0.0]
            lnsh = gsl_sf_result_struct()
            gsl_sf_lnsinh_e(eta, lnsh)
            legendre_H3d_lnnorm(ell, lambda_, (lnN, 0))
            ln_abslam = _log(abs_lam)
            lnpre_val = 0.5 * (1.1447298858494002 + lnN[0] - 0.6931471805599453 - lnsh.val) - ln_abslam
            lnpre_err = lnsh.err
            lnpre_err += 2.220446049250313e-16 * (0.5 * (1.8378770664093453 + abs(lnN[0])) + abs(ln_abslam))
            lnpre_err += 4.440892098500626e-16 * abs(lnpre_val)
            stat_e = gsl_sf_exp_mult_err_e(lnpre_val + lm[0], lnpre_err, P.val, P.err, result)
            return stat_e if stat_e != 0 else stat_P if stat_P != 0 else 0
    else:
        coth_eta = _fdiv(1.0, _tanh(eta))
        coth_err_mult = abs(eta) + 1.0
        rH = gsl_sf_result_struct()
        stat_CF1 = legendre_H3d_CF1_ser(ell, lambda_, coth_eta, rH)
        Hl = 1.4916681462400413e-154
        Hlp1 = rH.val * Hl
        for lp in range(ell, 0, -1):
            root_term_0 = _hypot(lambda_, float(lp))
            root_term_1 = _hypot(lambda_, lp + 1.0)
            Hlm1 = ((2.0 * lp + 1.0) * coth_eta * Hl - root_term_1 * Hlp1) / root_term_0 if root_term_0 else _fdiv((2.0 * lp + 1.0) * coth_eta * Hl - root_term_1 * Hlp1, root_term_0)
            Hlp1 = Hl
            Hl = Hlm1
        if abs(Hl) > abs(Hlp1):
            H0 = gsl_sf_result_struct()
            stat_H0 = gsl_sf_legendre_H3d_0_e(lambda_, eta, H0)
            result.val = (1.4916681462400413e-154 / Hl if Hl else _fdiv(1.4916681462400413e-154, Hl)) * H0.val
            result.err = _fdiv(1.4916681462400413e-154, abs(Hl)) * H0.err
            result.err += abs(rH.err / rH.val if rH.val else _fdiv(rH.err, rH.val)) * (ell + 1.0) * coth_err_mult * abs(result.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_H0 if stat_H0 != 0 else stat_CF1 if stat_CF1 != 0 else 0
        else:
            H1 = gsl_sf_result_struct()
            stat_H1 = gsl_sf_legendre_H3d_1_e(lambda_, eta, H1)
            result.val = (1.4916681462400413e-154 / Hlp1 if Hlp1 else _fdiv(1.4916681462400413e-154, Hlp1)) * H1.val
            result.err = _fdiv(1.4916681462400413e-154, abs(Hlp1)) * H1.err
            result.err += abs(rH.err / rH.val if rH.val else _fdiv(rH.err, rH.val)) * (ell + 1.0) * coth_err_mult * abs(result.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_H1 if stat_H1 != 0 else stat_CF1 if stat_CF1 != 0 else 0

def gsl_sf_legendre_H3d_array(lmax, lambda_, eta, result_array):
    result_array_b, result_array_o = result_array or _N
    if eta < 0.0 or lmax < 0:
        for ell in range(lmax + 1):
            result_array_b[result_array_o + ell] = 0.0
        gsl_error('domain error', 1)
        return 1
    elif eta > 709.782712893384:
        for ell in range(lmax + 1):
            result_array_b[result_array_o + ell] = 0.0
        gsl_error('overflow', 16)
        return 16
    elif lmax == 0:
        H0 = gsl_sf_result_struct()
        stat = gsl_sf_legendre_H3d_e(0, lambda_, eta, H0)
        result_array_b[result_array_o] = H0.val
        return stat
    else:
        r_Hlp1 = gsl_sf_result_struct()
        r_Hl = gsl_sf_result_struct()
        stat_lmax = gsl_sf_legendre_H3d_e(lmax, lambda_, eta, r_Hlp1)
        stat_lmaxm1 = gsl_sf_legendre_H3d_e(lmax - 1, lambda_, eta, r_Hl)
        stat_max = stat_lmax if stat_lmax != 0 else stat_lmaxm1 if stat_lmaxm1 != 0 else 0
        coth_eta = _fdiv(1.0, _tanh(eta))
        stat_recursion = 0
        Hlp1 = r_Hlp1.val
        Hl = r_Hl.val
        result_array_b[result_array_o + lmax] = Hlp1
        result_array_b[result_array_o + (lmax - 1)] = Hl
        for ell in range(lmax - 1, 0, -1):
            root_term_0 = _hypot(lambda_, float(ell))
            root_term_1 = _hypot(lambda_, ell + 1.0)
            Hlm1 = ((2.0 * ell + 1.0) * coth_eta * Hl - root_term_1 * Hlp1) / root_term_0 if root_term_0 else _fdiv((2.0 * ell + 1.0) * coth_eta * Hl - root_term_1 * Hlp1, root_term_0)
            result_array_b[result_array_o + (ell - 1)] = Hlm1
            if not Hlm1 < 1.7976931348623157e+308:
                stat_recursion = 16
            Hlp1 = Hl
            Hl = Hlm1
        return stat_recursion if stat_recursion != 0 else stat_max if stat_max != 0 else 0

def gsl_sf_legendre_H3d_0(lambda_, eta):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_H3d_0_e(lambda_, eta, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_H3d_0_e(lambda, eta, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_H3d_1(lambda_, eta):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_H3d_1_e(lambda_, eta, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_H3d_1_e(lambda, eta, &result)', status)
        return result.val
    return result.val

def gsl_sf_legendre_H3d(l, lambda_, eta):
    result = gsl_sf_result_struct()
    status = gsl_sf_legendre_H3d_e(l, lambda_, eta, result)
    if status != 0:
        gsl_error('gsl_sf_legendre_H3d_e(l, lambda, eta, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.legendre_con import gsl_sf_conicalP_large_x_e, gsl_sf_conicalP_xgt1_neg_mu_largetau_e
from ..specfunc.trig_.sin_cos import gsl_sf_cos_e, gsl_sf_sin_e, gsl_sf_sin_err_e
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
from ..specfunc.gamma import gsl_sf_lngamma_complex_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ..specfunc.trig import gsl_sf_lnsinh_e
