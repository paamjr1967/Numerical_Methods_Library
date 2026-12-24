"""Translated from specfunc/legendre_con.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Copyright (C) 2010 Brian Gough
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _acos, _acosh, _atan, _atan2, _cosh, _fdiv, _log, _nan, _pow, _sin, _sinh, _sqrt, _tan, _tanh
from .._types import gsl_sf_result_struct

def conicalP_negmu_xlt1_CF1(mu, ell, tau, x, result):
    RECUR_BIG = 1.3407807929942596e+154
    maxiter = 5000
    n = 1
    xi = _fdiv(x, _sqrt(1.0 - x) * _sqrt(1.0 + x))
    Anm2 = 1.0
    Bnm2 = 0.0
    Anm1 = 0.0
    Bnm1 = 1.0
    a1 = 1.0
    b1 = 2.0 * (mu + ell + 1.0) * xi
    An = b1 * Anm1 + a1 * Anm2
    Bn = b1 * Bnm1 + a1 * Bnm2
    fn = An / Bn if Bn else _fdiv(An, Bn)
    while n < maxiter:
        n += 1
        Anm2 = Anm1
        Bnm2 = Bnm1
        Anm1 = An
        Bnm1 = Bn
        an = tau * tau + (mu - 0.5 + ell + n) * (mu - 0.5 + ell + n)
        bn = 2.0 * (ell + mu + n) * xi
        An = bn * Anm1 + an * Anm2
        Bn = bn * Bnm1 + an * Bnm2
        if abs(An) > RECUR_BIG or abs(Bn) > RECUR_BIG:
            An = An / RECUR_BIG if RECUR_BIG else _fdiv(An, RECUR_BIG)
            Bn = Bn / RECUR_BIG if RECUR_BIG else _fdiv(Bn, RECUR_BIG)
            Anm1 = Anm1 / RECUR_BIG if RECUR_BIG else _fdiv(Anm1, RECUR_BIG)
            Bnm1 = Bnm1 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm1, RECUR_BIG)
            Anm2 = Anm2 / RECUR_BIG if RECUR_BIG else _fdiv(Anm2, RECUR_BIG)
            Bnm2 = Bnm2 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm2, RECUR_BIG)
        old_fn = fn
        fn = An / Bn if Bn else _fdiv(An, Bn)
        del_ = old_fn / fn if fn else _fdiv(old_fn, fn)
        if abs(del_ - 1.0) < 4.440892098500626e-16:
            break
    result.val = fn
    result.err = 8.881784197001252e-16 * (_sqrt(float(n)) + 1.0) * abs(fn)
    if n >= maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def conicalP_negmu_xgt1_CF1(mu, ell, tau, x, result):
    maxk = 20000
    gamma = 1.0 - _fdiv(1.0, x * x)
    pre = _fdiv(_sqrt(x - 1.0) * _sqrt(x + 1.0), x * (2.0 * (ell + mu + 1.0)))
    tk = 1.0
    sum = 1.0
    rhok = 0.0
    for k in range(1, maxk):
        tlk = 2.0 * (ell + mu + k)
        l1k = ell + mu - 0.5 + 1.0 + k
        ak = _fdiv(-(tau * tau + l1k * l1k), tlk * (tlk + 2.0)) * gamma
        rhok = _fdiv(-ak * (1.0 + rhok), 1.0 + ak * (1.0 + rhok))
        tk *= rhok
        sum += tk
        if abs(tk / sum if sum else _fdiv(tk, sum)) < 2.220446049250313e-16:
            break
    else:
        k = max(1, maxk)
    result.val = pre * sum
    result.err = abs(pre * tk)
    result.err += 4.440892098500626e-16 * (_sqrt(float(k)) + 1.0) * abs(pre * sum)
    if k >= maxk:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def olver_U1(beta2, p):
    return _fdiv(p - 1.0, 24.0 * (1.0 + beta2)) * (3.0 + beta2 * (2.0 + 5.0 * p * (1.0 + p)))

def olver_U2(beta2, p):
    beta4 = beta2 * beta2
    p2 = p * p
    poly1 = 4.0 * beta4 + 84.0 * beta2 - 63.0
    poly2 = 16.0 * beta4 + 90.0 * beta2 - 81.0
    poly3 = beta2 * p2 * (97.0 * beta2 - 432.0 + 77.0 * p * (beta2 - 6.0) - 385.0 * beta2 * p2 * (1.0 + p))
    return _fdiv(1.0 - p, 1152.0 * (1.0 + beta2)) * (poly1 + poly2 + poly3)

def gsl_sf_conicalP_xlt1_large_neg_mu_e(mu, tau, x, result, ln_multiplier):
    beta = tau / mu if mu else _fdiv(tau, mu)
    beta2 = beta * beta
    S = beta * _acos(_fdiv(1.0 - beta2, 1.0 + beta2))
    p = _fdiv(x, _sqrt(beta2 * (1.0 - x * x) + 1.0))
    lg_mup1 = gsl_sf_result_struct()
    lg_stat = gsl_sf_lngamma_e(mu + 1.0, lg_mup1)
    ln_pre_1 = 0.5 * mu * (S - _log(1.0 + beta2) + _log(_fdiv(1.0 - p, 1.0 + p))) - lg_mup1.val
    ln_pre_2 = -0.25 * _log(1.0 + beta2 * (1.0 - x))
    ln_pre_3 = -tau * _atan(p * beta)
    ln_pre = ln_pre_1 + ln_pre_2 + ln_pre_3
    sum = 1.0 - (olver_U1(beta2, p) / mu if mu else _fdiv(olver_U1(beta2, p), mu)) + _fdiv(olver_U2(beta2, p), mu * mu)
    if sum == 0.0:
        result.val = 0.0
        result.err = 0.0
        ln_multiplier[0][ln_multiplier[1]] = 0.0
        return 0
    else:
        stat_e = gsl_sf_exp_mult_e(ln_pre, sum, result)
        if stat_e != 0:
            result.val = sum
            result.err = 4.440892098500626e-16 * abs(sum)
            ln_multiplier[0][ln_multiplier[1]] = ln_pre
        else:
            ln_multiplier[0][ln_multiplier[1]] = 0.0
        return lg_stat

def olver_B0_xi(mu, xi):
    return _fdiv(1.0 - 4.0 * mu * mu, 8.0 * xi) * (_fdiv(1.0, _tanh(xi)) - (1.0 / xi if xi else _fdiv(1.0, xi)))

def olver_A1_xi(mu, xi, x):
    B = olver_B0_xi(mu, xi)
    if abs(x - 1.0) < 0.0001220703125:
        y = x - 1.0
        s = -0.3333333333333333 + y * (0.13333333333333333 - y * (0.06455026455026455 - 0.031887125220458556 * y))
        psi = (4.0 * mu * mu - 1.0) / 16.0 * s
    else:
        psi = (4.0 * mu * mu - 1.0) / 16.0 * (_fdiv(1.0, x * x - 1.0) - _fdiv(1.0, xi * xi))
    return 0.5 * xi * xi * B * B + (mu + 0.5) * B - psi + mu / 6.0 * (0.25 - mu * mu)

def olver_B0_th(mu, theta):
    return _fdiv(-(1.0 - 4.0 * mu * mu), 8.0 * theta) * (_fdiv(1.0, _tan(theta)) - (1.0 / theta if theta else _fdiv(1.0, theta)))

def olver_A1_th(mu, theta, x):
    B = olver_B0_th(mu, theta)
    if abs(x - 1.0) < 0.0001220703125:
        y = 1.0 - x
        s = -0.3333333333333333 + y * (0.13333333333333333 - y * (0.06455026455026455 - 0.031887125220458556 * y))
        psi = (4.0 * mu * mu - 1.0) / 16.0 * s
    else:
        psi = (4.0 * mu * mu - 1.0) / 16.0 * (_fdiv(1.0, x * x - 1.0) + _fdiv(1.0, theta * theta))
    return -0.5 * theta * theta * B * B + (mu + 0.5) * B - psi + mu / 6.0 * (0.25 - mu * mu)

def gsl_sf_conicalP_xgt1_neg_mu_largetau_e(mu, tau, x, acosh_x, result, ln_multiplier):
    xi = acosh_x
    J_mup1 = gsl_sf_result_struct()
    J_mu = gsl_sf_result_struct()
    if xi < 0.0001220703125:
        ln_xi_pre = -xi * xi / 6.0
    else:
        lnshxi = gsl_sf_result_struct()
        gsl_sf_lnsinh_e(xi, lnshxi)
        ln_xi_pre = _log(xi) - lnshxi.val
    ln_pre = 0.5 * ln_xi_pre - mu * _log(tau)
    arg = tau * xi
    gsl_sf_bessel_Jnu_e(mu + 1.0, arg, J_mup1)
    gsl_sf_bessel_Jnu_e(mu, arg, J_mu)
    J_mum1 = -J_mup1.val + (2.0 * mu / arg if arg else _fdiv(2.0 * mu, arg)) * J_mu.val
    sumA = 1.0 - _fdiv(olver_A1_xi(-mu, xi, x), tau * tau)
    sumB = olver_B0_xi(-mu, xi)
    sum = J_mu.val * sumA - (xi / tau if tau else _fdiv(xi, tau)) * J_mum1 * sumB
    if sum == 0.0:
        result.val = 0.0
        result.err = 0.0
        ln_multiplier[0][ln_multiplier[1]] = 0.0
        return 0
    else:
        stat_e = gsl_sf_exp_mult_e(ln_pre, sum, result)
        if stat_e != 0:
            result.val = sum
            result.err = 4.440892098500626e-16 * abs(sum)
            ln_multiplier[0][ln_multiplier[1]] = ln_pre
        else:
            ln_multiplier[0][ln_multiplier[1]] = 0.0
        return 0

def gsl_sf_conicalP_xlt1_neg_mu_largetau_e(mu, tau, x, acos_x, result, ln_multiplier):
    theta = acos_x
    I_mup1 = gsl_sf_result_struct()
    I_mu = gsl_sf_result_struct()
    if theta < 0.0001220703125:
        ln_th_pre = theta * theta / 6.0
    else:
        ln_th_pre = _log(_fdiv(theta, _sin(theta)))
    ln_pre = 0.5 * ln_th_pre - mu * _log(tau)
    arg = tau * theta
    gsl_sf_bessel_Inu_e(mu + 1.0, arg, I_mup1)
    gsl_sf_bessel_Inu_e(mu, arg, I_mu)
    I_mum1 = I_mup1.val + (2.0 * mu / arg if arg else _fdiv(2.0 * mu, arg)) * I_mu.val
    sumA = 1.0 - _fdiv(olver_A1_th(-mu, theta, x), tau * tau)
    sumB = olver_B0_th(-mu, theta)
    sum = I_mu.val * sumA - (theta / tau if tau else _fdiv(theta, tau)) * I_mum1 * sumB
    sumerr = abs(I_mu.err * sumA)
    sumerr += abs((I_mup1.err * theta / tau if tau else _fdiv(I_mup1.err * theta, tau)) * sumB)
    sumerr += abs((I_mu.err * theta / tau if tau else _fdiv(I_mu.err * theta, tau)) * sumB * 2.0 * mu / arg if arg else _fdiv((I_mu.err * theta / tau if tau else _fdiv(I_mu.err * theta, tau)) * sumB * 2.0 * mu, arg))
    if sum == 0.0:
        result.val = 0.0
        result.err = 0.0
        ln_multiplier[0][ln_multiplier[1]] = 0.0
        return 0
    else:
        stat_e = gsl_sf_exp_mult_e(ln_pre, sum, result)
        if stat_e != 0:
            result.val = sum
            result.err = sumerr
            result.err += 2.220446049250313e-16 * abs(sum)
            ln_multiplier[0][ln_multiplier[1]] = ln_pre
        else:
            ln_multiplier[0][ln_multiplier[1]] = 0.0
        return 0

def conicalP_hyperg_large_x(mu, tau, y, reF, imF):
    kmax = 1000
    re_a = 0.25 - 0.5 * mu
    re_b = 0.75 - 0.5 * mu
    re_c = 1.0
    im_a = -0.5 * tau
    im_b = -0.5 * tau
    im_c = -tau
    re_sum = 1.0
    im_sum = 0.0
    re_term = 1.0
    im_term = 0.0
    for k in range(1, kmax + 1):
        re_ak = re_a + k - 1.0
        re_bk = re_b + k - 1.0
        re_ck = re_c + k - 1.0
        im_ak = im_a
        im_bk = im_b
        im_ck = im_c
        den = re_ck * re_ck + im_ck * im_ck
        re_multiplier = ((re_ak * re_bk - im_ak * im_bk) * re_ck + im_ck * (im_ak * re_bk + re_ak * im_bk)) / den if den else _fdiv((re_ak * re_bk - im_ak * im_bk) * re_ck + im_ck * (im_ak * re_bk + re_ak * im_bk), den)
        im_multiplier = ((im_ak * re_bk + re_ak * im_bk) * re_ck - im_ck * (re_ak * re_bk - im_ak * im_bk)) / den if den else _fdiv((im_ak * re_bk + re_ak * im_bk) * re_ck - im_ck * (re_ak * re_bk - im_ak * im_bk), den)
        re_tmp = re_multiplier * re_term - im_multiplier * im_term
        im_tmp = im_multiplier * re_term + re_multiplier * im_term
        asum = abs(re_sum) + abs(im_sum)
        re_term = (y / k if k else _fdiv(y, k)) * re_tmp
        im_term = (y / k if k else _fdiv(y, k)) * im_tmp
        if abs(re_term / asum if asum else _fdiv(re_term, asum)) < 2.220446049250313e-16 and abs(im_term / asum if asum else _fdiv(im_term, asum)) < 2.220446049250313e-16:
            break
        re_sum += re_term
        im_sum += im_term
    else:
        k = max(1, kmax + 1)
    reF[0][reF[1]] = re_sum
    imF[0][imF[1]] = im_sum
    if k == kmax:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_conicalP_large_x_e(mu, tau, x, result, ln_multiplier):
    y = _fdiv(1.0, x * x) if x < 6.703903964971298e+153 else 0.0
    reF = [0.0]
    imF = [0.0]
    stat_F = conicalP_hyperg_large_x(mu, tau, y, (reF, 0), (imF, 0))
    lgr_num = gsl_sf_result_struct()
    lgth_num = gsl_sf_result_struct()
    lgr_den = gsl_sf_result_struct()
    lgth_den = gsl_sf_result_struct()
    stat_gn = gsl_sf_lngamma_complex_e(0.0, tau, lgr_num, lgth_num)
    stat_gd = gsl_sf_lngamma_complex_e(0.5 - mu, tau, lgr_den, lgth_den)
    angle = lgth_num.val - lgth_den.val + _atan2(imF[0], reF[0])
    lnx = _log(x)
    lnxp1 = _log(x + 1.0)
    lnxm1 = _log(x - 1.0)
    lnpre_const = -0.22579135264472744
    lnpre_comm = (mu - 0.5) * lnx - 0.5 * mu * (lnxp1 + lnxm1)
    lnpre_err = 2.040453435558193e-16 + 2.220446049250313e-16 * abs((mu - 0.5) * lnx) + 2.220446049250313e-16 * abs(0.5 * mu) * (abs(lnxp1) + abs(lnxm1))
    cos_result = gsl_sf_result_struct()
    stat_cos = gsl_sf_cos_e(angle + tau * (_log(x) + 0.6931471805599453), cos_result)
    status = stat_cos if stat_cos != 0 else stat_gd if stat_gd != 0 else stat_gn if stat_gn != 0 else stat_F if stat_F != 0 else 0
    if cos_result.val == 0.0:
        result.val = 0.0
        result.err = 0.0
        return status
    else:
        lnFf_val = 0.5 * _log(reF[0] * reF[0] + imF[0] * imF[0]) + lgr_num.val - lgr_den.val
        lnFf_err = lgr_num.err + lgr_den.err + 2.220446049250313e-16 * abs(lnFf_val)
        lnnoc_val = lnpre_const + lnpre_comm + lnFf_val
        lnnoc_err = lnpre_err + lnFf_err + 2.220446049250313e-16 * abs(lnnoc_val)
        stat_e = gsl_sf_exp_mult_err_e(lnnoc_val, lnnoc_err, cos_result.val, cos_result.err, result)
        if stat_e == 0:
            ln_multiplier[0][ln_multiplier[1]] = 0.0
        else:
            result.val = cos_result.val
            result.err = cos_result.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            ln_multiplier[0][ln_multiplier[1]] = lnnoc_val
        return status

def conicalP_xlt1_hyperg_A(mu, tau, x, result):
    x2 = x * x
    err_amp = 1.0 + _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - abs(x)))
    pre_val = _fdiv(1.772453850905516, _pow(0.5 * _sqrt(1.0 - x2), mu))
    pre_err = err_amp * 2.220446049250313e-16 * (abs(mu) + 1.0) * abs(pre_val)
    ln_g1 = gsl_sf_result_struct()
    ln_g2 = gsl_sf_result_struct()
    arg_g1 = gsl_sf_result_struct()
    arg_g2 = gsl_sf_result_struct()
    F1 = gsl_sf_result_struct()
    F2 = gsl_sf_result_struct()
    pre1 = gsl_sf_result_struct()
    pre2 = gsl_sf_result_struct()
    stat_F1 = gsl_sf_hyperg_2F1_conj_e(0.25 - 0.5 * mu, 0.5 * tau, 0.5, x2, F1)
    stat_F2 = gsl_sf_hyperg_2F1_conj_e(0.75 - 0.5 * mu, 0.5 * tau, 1.5, x2, F2)
    status = stat_F1 if stat_F1 != 0 else stat_F2 if stat_F2 != 0 else 0
    gsl_sf_lngamma_complex_e(0.75 - 0.5 * mu, -0.5 * tau, ln_g1, arg_g1)
    gsl_sf_lngamma_complex_e(0.25 - 0.5 * mu, -0.5 * tau, ln_g2, arg_g2)
    gsl_sf_exp_err_e(-2.0 * ln_g1.val, 2.0 * ln_g1.err, pre1)
    gsl_sf_exp_err_e(-2.0 * ln_g2.val, 2.0 * ln_g2.err, pre2)
    pre2.val *= -2.0 * x
    pre2.err *= 2.0 * abs(x)
    pre2.err += 2.220446049250313e-16 * abs(pre2.val)
    t1_val = pre1.val * F1.val
    t1_err = abs(pre1.val) * F1.err + pre1.err * abs(F1.val)
    t2_val = pre2.val * F2.val
    t2_err = abs(pre2.val) * F2.err + pre2.err * abs(F2.val)
    result.val = pre_val * (t1_val + t2_val)
    result.err = pre_val * (t1_err + t2_err)
    result.err += pre_err * abs(t1_val + t2_val)
    result.err += 4.440892098500626e-16 * abs(result.val)
    return status

def conicalP_0_V(t, f, tau, sgn, V0, V1):
    C = [0.0] * 8
    T = [0.0] * 8
    H = [0.0] * 8
    V = [0.0] * 12
    T[0] = 1.0
    H[0] = 1.0
    V[0] = 1.0
    for i in range(1, 7 + 1):
        T[i] = T[i - 1] * t
        H[i] = H[i - 1] * (t * f)
    for i in range(1, 11 + 1):
        V[i] = V[i - 1] * tau
    C[0] = 1.0
    C[1] = _fdiv(H[1] - 1.0, 8.0 * T[1])
    C[2] = _fdiv(9.0 * H[2] + 6.0 * H[1] - 15.0 - sgn * 8.0 * T[2], 128.0 * T[2])
    C[3] = _fdiv(5.0 * (15.0 * H[3] + 27.0 * H[2] + 21.0 * H[1] - 63.0 - sgn * T[2] * (16.0 * H[1] + 24.0)), 1024.0 * T[3])
    C[4] = _fdiv(7.0 * (525.0 * H[4] + 1500.0 * H[3] + 2430.0 * H[2] + 1980.0 * H[1] - 6435.0 + 192.0 * T[4] - sgn * T[2] * (720.0 * H[2] + 1600.0 * H[1] + 2160.0)), 32768.0 * T[4])
    C[5] = _fdiv(21.0 * (2835.0 * H[5] + 11025.0 * H[4] + 24750.0 * H[3] + 38610.0 * H[2] + 32175.0 * H[1] - 109395.0 + T[4] * (1984.0 * H[1] + 4032.0) - sgn * T[2] * (4800.0 * H[3] + 15120.0 * H[2] + 26400.0 * H[1] + 34320.0)), 262144.0 * T[5])
    C[6] = _fdiv(11.0 * (218295.0 * H[6] + 1071630.0 * H[5] + 3009825.0 * H[4] + 6142500.0 * H[3] + 9398025.0 * H[2] + 7936110.0 * H[1] - 27776385.0 + T[4] * (254016.0 * H[2] + 749952.0 * H[1] + 1100736.0) - sgn * T[2] * (441000.0 * H[4] + 1814400.0 * H[3] + 4127760.0 * H[2] + 6552000.0 * H[1] + 8353800.0 + 31232.0 * T[4])), 4194304.0 * T[6])
    V0[0][V0[1]] = C[0] + (((-4.0 * C[3] / T[1] if T[1] else _fdiv(-4.0 * C[3], T[1])) + C[4]) / V[4] if V[4] else _fdiv((-4.0 * C[3] / T[1] if T[1] else _fdiv(-4.0 * C[3], T[1])) + C[4], V[4])) + (((-192.0 * C[5] / T[3] if T[3] else _fdiv(-192.0 * C[5], T[3])) + (144.0 * C[6] / T[2] if T[2] else _fdiv(144.0 * C[6], T[2]))) / V[8] if V[8] else _fdiv((-192.0 * C[5] / T[3] if T[3] else _fdiv(-192.0 * C[5], T[3])) + (144.0 * C[6] / T[2] if T[2] else _fdiv(144.0 * C[6], T[2])), V[8])) + sgn * ((-C[2] / V[2] if V[2] else _fdiv(-C[2], V[2])) + (((-24.0 * C[4] / T[2] if T[2] else _fdiv(-24.0 * C[4], T[2])) + (12.0 * C[5] / T[1] if T[1] else _fdiv(12.0 * C[5], T[1])) - C[6]) / V[6] if V[6] else _fdiv((-24.0 * C[4] / T[2] if T[2] else _fdiv(-24.0 * C[4], T[2])) + (12.0 * C[5] / T[1] if T[1] else _fdiv(12.0 * C[5], T[1])) - C[6], V[6])) + ((-1920.0 * C[6] / T[4] if T[4] else _fdiv(-1920.0 * C[6], T[4])) / V[10] if V[10] else _fdiv(-1920.0 * C[6] / T[4] if T[4] else _fdiv(-1920.0 * C[6], T[4]), V[10])))
    V1[0][V1[1]] = (C[1] / V[1] if V[1] else _fdiv(C[1], V[1])) + ((8.0 * ((C[3] / T[2] if T[2] else _fdiv(C[3], T[2])) - (C[4] / T[1] if T[1] else _fdiv(C[4], T[1]))) + C[5]) / V[5] if V[5] else _fdiv(8.0 * ((C[3] / T[2] if T[2] else _fdiv(C[3], T[2])) - (C[4] / T[1] if T[1] else _fdiv(C[4], T[1]))) + C[5], V[5])) + (((384.0 * C[5] / T[4] if T[4] else _fdiv(384.0 * C[5], T[4])) - (768.0 * C[6] / T[3] if T[3] else _fdiv(768.0 * C[6], T[3]))) / V[9] if V[9] else _fdiv((384.0 * C[5] / T[4] if T[4] else _fdiv(384.0 * C[5], T[4])) - (768.0 * C[6] / T[3] if T[3] else _fdiv(768.0 * C[6], T[3])), V[9])) + sgn * ((((2.0 * C[2] / T[1] if T[1] else _fdiv(2.0 * C[2], T[1])) - C[3]) / V[3] if V[3] else _fdiv((2.0 * C[2] / T[1] if T[1] else _fdiv(2.0 * C[2], T[1])) - C[3], V[3])) + (((48.0 * C[4] / T[3] if T[3] else _fdiv(48.0 * C[4], T[3])) - (72.0 * C[5] / T[2] if T[2] else _fdiv(72.0 * C[5], T[2])) + (18.0 * C[6] / T[1] if T[1] else _fdiv(18.0 * C[6], T[1]))) / V[7] if V[7] else _fdiv((48.0 * C[4] / T[3] if T[3] else _fdiv(48.0 * C[4], T[3])) - (72.0 * C[5] / T[2] if T[2] else _fdiv(72.0 * C[5], T[2])) + (18.0 * C[6] / T[1] if T[1] else _fdiv(18.0 * C[6], T[1])), V[7])) + ((3840.0 * C[6] / T[5] if T[5] else _fdiv(3840.0 * C[6], T[5])) / V[11] if V[11] else _fdiv(3840.0 * C[6] / T[5] if T[5] else _fdiv(3840.0 * C[6], T[5]), V[11])))
    return 0

def conicalP_1_V(t, f, tau, sgn, V0, V1):
    C = [0.0] * 8
    T = [0.0] * 8
    H = [0.0] * 8
    V = [0.0] * 12
    T[0] = 1.0
    H[0] = 1.0
    V[0] = 1.0
    for i in range(1, 7 + 1):
        T[i] = T[i - 1] * t
        H[i] = H[i - 1] * (t * f)
    for i in range(1, 11 + 1):
        V[i] = V[i - 1] * tau
    Cm1 = -1.0
    C[0] = _fdiv(3.0 * (1.0 - H[1]), 8.0 * T[1])
    C[1] = _fdiv(-15.0 * H[2] + 6.0 * H[1] + 9.0 + sgn * 8.0 * T[2], 128.0 * T[2])
    C[2] = _fdiv(3.0 * (-35.0 * H[3] - 15.0 * H[2] + 15.0 * H[1] + 35.0 + sgn * T[2] * (32.0 * H[1] + 8.0)), 1024.0 * T[3])
    C[3] = _fdiv(-4725.0 * H[4] - 6300.0 * H[3] - 3150.0 * H[2] + 3780.0 * H[1] + 10395.0 - 1216.0 * T[4] + sgn * T[2] * (6000.0 * H[2] + 5760.0 * H[1] + 1680.0), 32768.0 * T[4])
    C[4] = _fdiv(7.0 * (-10395.0 * H[5] - 23625.0 * H[4] - 28350.0 * H[3] - 14850.0 * H[2] + 19305.0 * H[1] + 57915.0 - T[4] * (6336.0 * H[1] + 6080.0) + sgn * T[2] * (16800.0 * H[3] + 30000.0 * H[2] + 25920.0 * H[1] + 7920.0)), 262144.0 * T[5])
    C[5] = _fdiv(-2837835.0 * H[6] - 9168390.0 * H[5] - 16372125.0 * H[4] - 18918900.0 * H[3] - 10135125.0 * H[2] + 13783770.0 * H[1] + 43648605.0 - T[4] * (3044160.0 * H[2] + 5588352.0 * H[1] + 4213440.0) + sgn * T[2] * (5556600.0 * H[4] + 14817600.0 * H[3] + 20790000.0 * H[2] + 17297280.0 * H[1] + 5405400.0 + 323072.0 * T[4]), 4194304.0 * T[6])
    C[6] = 0.0
    V0[0][V0[1]] = C[0] + (((-4.0 * C[3] / T[1] if T[1] else _fdiv(-4.0 * C[3], T[1])) + C[4]) / V[4] if V[4] else _fdiv((-4.0 * C[3] / T[1] if T[1] else _fdiv(-4.0 * C[3], T[1])) + C[4], V[4])) + (((-192.0 * C[5] / T[3] if T[3] else _fdiv(-192.0 * C[5], T[3])) + (144.0 * C[6] / T[2] if T[2] else _fdiv(144.0 * C[6], T[2]))) / V[8] if V[8] else _fdiv((-192.0 * C[5] / T[3] if T[3] else _fdiv(-192.0 * C[5], T[3])) + (144.0 * C[6] / T[2] if T[2] else _fdiv(144.0 * C[6], T[2])), V[8])) + sgn * ((-C[2] / V[2] if V[2] else _fdiv(-C[2], V[2])) + (((-24.0 * C[4] / T[2] if T[2] else _fdiv(-24.0 * C[4], T[2])) + (12.0 * C[5] / T[1] if T[1] else _fdiv(12.0 * C[5], T[1])) - C[6]) / V[6] if V[6] else _fdiv((-24.0 * C[4] / T[2] if T[2] else _fdiv(-24.0 * C[4], T[2])) + (12.0 * C[5] / T[1] if T[1] else _fdiv(12.0 * C[5], T[1])) - C[6], V[6])))
    V1[0][V1[1]] = (C[1] / V[1] if V[1] else _fdiv(C[1], V[1])) + ((8.0 * ((C[3] / T[2] if T[2] else _fdiv(C[3], T[2])) - (C[4] / T[1] if T[1] else _fdiv(C[4], T[1]))) + C[5]) / V[5] if V[5] else _fdiv(8.0 * ((C[3] / T[2] if T[2] else _fdiv(C[3], T[2])) - (C[4] / T[1] if T[1] else _fdiv(C[4], T[1]))) + C[5], V[5])) + (((384.0 * C[5] / T[4] if T[4] else _fdiv(384.0 * C[5], T[4])) - (768.0 * C[6] / T[3] if T[3] else _fdiv(768.0 * C[6], T[3]))) / V[9] if V[9] else _fdiv((384.0 * C[5] / T[4] if T[4] else _fdiv(384.0 * C[5], T[4])) - (768.0 * C[6] / T[3] if T[3] else _fdiv(768.0 * C[6], T[3])), V[9])) + sgn * (Cm1 * V[1] + (((2.0 * C[2] / T[1] if T[1] else _fdiv(2.0 * C[2], T[1])) - C[3]) / V[3] if V[3] else _fdiv((2.0 * C[2] / T[1] if T[1] else _fdiv(2.0 * C[2], T[1])) - C[3], V[3])) + (((48.0 * C[4] / T[3] if T[3] else _fdiv(48.0 * C[4], T[3])) - (72.0 * C[5] / T[2] if T[2] else _fdiv(72.0 * C[5], T[2])) + (18.0 * C[6] / T[1] if T[1] else _fdiv(18.0 * C[6], T[1]))) / V[7] if V[7] else _fdiv((48.0 * C[4] / T[3] if T[3] else _fdiv(48.0 * C[4], T[3])) - (72.0 * C[5] / T[2] if T[2] else _fdiv(72.0 * C[5], T[2])) + (18.0 * C[6] / T[1] if T[1] else _fdiv(18.0 * C[6], T[1])), V[7])))
    return 0

def gsl_sf_conicalP_0_e(lambda_, x, result):
    if x <= -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 1.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif lambda_ == 0.0:
        K = gsl_sf_result_struct()
        if x < 1.0:
            th = _acos(x)
            s = _sin(0.5 * th)
            stat_K = gsl_sf_ellint_Kcomp_e(s, 0, K)
            result.val = 0.6366197723675814 * K.val
            result.err = 0.6366197723675814 * K.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_K
        else:
            xi = _acosh(x)
            c = _cosh(0.5 * xi)
            t = _tanh(0.5 * xi)
            stat_K = gsl_sf_ellint_Kcomp_e(t, 0, K)
            result.val = (0.6366197723675814 / c if c else _fdiv(0.6366197723675814, c)) * K.val
            result.err = (0.6366197723675814 / c if c else _fdiv(0.6366197723675814, c)) * K.err
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_K
    elif (x <= 0.0 and lambda_ < 1000.0 or (x < 0.1 and lambda_ < 17.0)) or (x < 0.2 and lambda_ < 5.0):
        return conicalP_xlt1_hyperg_A(0.0, lambda_, x, result)
    elif x <= 0.2 and lambda_ < 17.0 or (x <= 1.5 and lambda_ < 20.0):
        return gsl_sf_hyperg_2F1_conj_e(0.5, lambda_, 1.0, (1.0 - x) / 2.0, result)
    elif 1.5 < x and lambda_ < (x if x > 20.0 else 20.0):
        P = gsl_sf_result_struct()
        lm = [0.0]
        stat_P = gsl_sf_conicalP_large_x_e(0.0, lambda_, x, P, (lm, 0))
        stat_e = gsl_sf_exp_mult_err_e(lm[0], 4.440892098500626e-16 * abs(lm[0]), P.val, P.err, result)
        return stat_e if stat_e != 0 else stat_P if stat_P != 0 else 0
    else:
        V0 = [0.0]
        V1 = [0.0]
        if x < 1.0:
            th = _acos(x)
            sth = _sqrt(1.0 - x * x)
            I0 = gsl_sf_result_struct()
            I1 = gsl_sf_result_struct()
            stat_I0 = gsl_sf_bessel_I0_scaled_e(th * lambda_, I0)
            stat_I1 = gsl_sf_bessel_I1_scaled_e(th * lambda_, I1)
            stat_I = stat_I0 if stat_I0 != 0 else stat_I1 if stat_I1 != 0 else 0
            stat_V = conicalP_0_V(th, x / sth if sth else _fdiv(x, sth), lambda_, -1.0, (V0, 0), (V1, 0))
            bessterm = V0[0] * I0.val + V1[0] * I1.val
            besserr = abs(V0[0]) * I0.err + abs(V1[0]) * I1.err
            arg1 = th * lambda_
            sqts = _sqrt(th / sth if sth else _fdiv(th, sth))
            stat_e = gsl_sf_exp_mult_err_e(arg1, 8.881784197001252e-16 * abs(arg1), sqts * bessterm, sqts * besserr, result)
            return stat_e if stat_e != 0 else stat_V if stat_V != 0 else stat_I if stat_I != 0 else 0
        else:
            sh = _sqrt(x - 1.0) * _sqrt(x + 1.0)
            xi = _log(x + sh)
            J0 = gsl_sf_result_struct()
            J1 = gsl_sf_result_struct()
            stat_J0 = gsl_sf_bessel_J0_e(xi * lambda_, J0)
            stat_J1 = gsl_sf_bessel_J1_e(xi * lambda_, J1)
            stat_J = stat_J0 if stat_J0 != 0 else stat_J1 if stat_J1 != 0 else 0
            stat_V = conicalP_0_V(xi, x / sh if sh else _fdiv(x, sh), lambda_, 1.0, (V0, 0), (V1, 0))
            bessterm = V0[0] * J0.val + V1[0] * J1.val
            besserr = abs(V0[0]) * J0.err + abs(V1[0]) * J1.err
            pre_val = _sqrt(xi / sh if sh else _fdiv(xi, sh))
            pre_err = 2.0 * abs(pre_val)
            result.val = pre_val * bessterm
            result.err = pre_val * besserr
            result.err += pre_err * abs(bessterm)
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_V if stat_V != 0 else stat_J if stat_J != 0 else 0

def gsl_sf_conicalP_1_e(lambda_, x, result):
    if x <= -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif lambda_ == 0.0:
        K = gsl_sf_result_struct()
        E = gsl_sf_result_struct()
        if x == 1.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        elif x < 1.0:
            if 1.0 - x < 1.4901161193847656e-08:
                err_amp = 1.0 if 1.0 > _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - x)) else _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - x))
                result.val = 0.17677669529663687 * _sqrt(1.0 - x) * (1.0 + 0.3125 * (1.0 - x))
                result.err = err_amp * 3.0 * 2.220446049250313e-16 * abs(result.val)
                return 0
            else:
                th = _acos(x)
                s = _sin(0.5 * th)
                c2 = 1.0 - s * s
                sth = _sin(th)
                pre = _fdiv(2.0, 3.141592653589793 * sth)
                stat_K = gsl_sf_ellint_Kcomp_e(s, 0, K)
                stat_E = gsl_sf_ellint_Ecomp_e(s, 0, E)
                result.val = pre * (E.val - c2 * K.val)
                result.err = pre * (E.err + abs(c2) * K.err)
                result.err += 4.440892098500626e-16 * abs(result.val)
                return stat_K if stat_K != 0 else stat_E if stat_E != 0 else 0
        elif x - 1.0 < 1.4901161193847656e-08:
            err_amp = 1.0 if 1.0 > _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - x)) else _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - x))
            result.val = -0.17677669529663687 * _sqrt(x - 1.0) * (1.0 - 0.3125 * (x - 1.0))
            result.err = err_amp * 3.0 * 2.220446049250313e-16 * abs(result.val)
            return 0
        else:
            xi = _acosh(x)
            c = _cosh(0.5 * xi)
            t = _tanh(0.5 * xi)
            sxi = _sinh(xi)
            pre = _fdiv(2.0, 3.141592653589793 * sxi) * c
            stat_K = gsl_sf_ellint_Kcomp_e(t, 0, K)
            stat_E = gsl_sf_ellint_Ecomp_e(t, 0, E)
            result.val = pre * (E.val - K.val)
            result.err = pre * (E.err + K.err)
            result.err += 4.440892098500626e-16 * abs(result.val)
            return stat_K if stat_K != 0 else stat_E if stat_E != 0 else 0
    elif (x <= 0.0 and lambda_ < 1000.0 or (x < 0.1 and lambda_ < 17.0)) or (x < 0.2 and lambda_ < 5.0):
        return conicalP_xlt1_hyperg_A(1.0, lambda_, x, result)
    elif x <= 0.2 and lambda_ < 17.0 or (x < 1.5 and lambda_ < 20.0):
        arg = abs(x * x - 1.0)
        sgn = float(1 if 1.0 - x >= 0.0 else -1)
        pre = 0.5 * (lambda_ * lambda_ + 0.25) * sgn * _sqrt(arg)
        F = gsl_sf_result_struct()
        stat_F = gsl_sf_hyperg_2F1_conj_e(1.5, lambda_, 2.0, (1.0 - x) / 2.0, F)
        result.val = pre * F.val
        result.err = abs(pre) * F.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_F
    elif 1.5 <= x and lambda_ < (x if x > 20.0 else 20.0):
        P = gsl_sf_result_struct()
        lm = [0.0]
        stat_P = gsl_sf_conicalP_large_x_e(1.0, lambda_, x, P, (lm, 0))
        stat_e = gsl_sf_exp_mult_err_e(lm[0], 4.440892098500626e-16 * abs(lm[0]), P.val, P.err, result)
        return stat_e if stat_e != 0 else stat_P if stat_P != 0 else 0
    else:
        V0 = [0.0]
        V1 = [0.0]
        if x < 1.0:
            sqrt_1mx = _sqrt(1.0 - x)
            sqrt_1px = _sqrt(1.0 + x)
            th = _acos(x)
            sth = sqrt_1mx * sqrt_1px
            I0 = gsl_sf_result_struct()
            I1 = gsl_sf_result_struct()
            stat_I0 = gsl_sf_bessel_I0_scaled_e(th * lambda_, I0)
            stat_I1 = gsl_sf_bessel_I1_scaled_e(th * lambda_, I1)
            stat_I = stat_I0 if stat_I0 != 0 else stat_I1 if stat_I1 != 0 else 0
            stat_V = conicalP_1_V(th, x / sth if sth else _fdiv(x, sth), lambda_, -1.0, (V0, 0), (V1, 0))
            bessterm = V0[0] * I0.val + V1[0] * I1.val
            besserr = abs(V0[0]) * I0.err + abs(V1[0]) * I1.err + 4.440892098500626e-16 * abs(V0[0] * I0.val) + 4.440892098500626e-16 * abs(V1[0] * I1.val)
            arg1 = th * lambda_
            sqts = _sqrt(th / sth if sth else _fdiv(th, sth))
            stat_e = gsl_sf_exp_mult_err_e(arg1, 4.440892098500626e-16 * abs(arg1), sqts * bessterm, sqts * besserr, result)
            result.err *= 1.0 / sqrt_1mx if sqrt_1mx else _fdiv(1.0, sqrt_1mx)
            return stat_e if stat_e != 0 else stat_V if stat_V != 0 else stat_I if stat_I != 0 else 0
        else:
            sqrt_xm1 = _sqrt(x - 1.0)
            sqrt_xp1 = _sqrt(x + 1.0)
            sh = sqrt_xm1 * sqrt_xp1
            xi = _log(x + sh)
            xi_lam = xi * lambda_
            J0 = gsl_sf_result_struct()
            J1 = gsl_sf_result_struct()
            stat_J0 = gsl_sf_bessel_J0_e(xi_lam, J0)
            stat_J1 = gsl_sf_bessel_J1_e(xi_lam, J1)
            stat_J = stat_J0 if stat_J0 != 0 else stat_J1 if stat_J1 != 0 else 0
            stat_V = conicalP_1_V(xi, x / sh if sh else _fdiv(x, sh), lambda_, 1.0, (V0, 0), (V1, 0))
            bessterm = V0[0] * J0.val + V1[0] * J1.val
            besserr = abs(V0[0]) * J0.err + abs(V1[0]) * J1.err + 2.2737367544323206e-13 * abs(V0[0] * J0.val) + 2.2737367544323206e-13 * abs(V1[0] * J1.val) + 2.220446049250313e-16 * abs(xi_lam * V0[0] * J1.val) + 2.220446049250313e-16 * abs(xi_lam * V1[0] * J0.val)
            pre = _sqrt(xi / sh if sh else _fdiv(xi, sh))
            result.val = pre * bessterm
            result.err = pre * besserr * sqrt_xp1 / sqrt_xm1 if sqrt_xm1 else _fdiv(pre * besserr * sqrt_xp1, sqrt_xm1)
            result.err += 8.881784197001252e-16 * abs(result.val)
            return stat_V if stat_V != 0 else stat_J if stat_J != 0 else 0

def gsl_sf_conicalP_half_e(lambda_, x, result):
    if x <= -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 1.0:
        err_amp = 1.0 + _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - abs(x)))
        ac = _acos(x)
        den = _sqrt(_sqrt(1.0 - x) * _sqrt(1.0 + x))
        result.val = (0.7978845608028654 / den if den else _fdiv(0.7978845608028654, den)) * _cosh(ac * lambda_)
        result.err = err_amp * 3.0 * 2.220446049250313e-16 * abs(result.val)
        result.err *= abs(ac * lambda_) + 1.0
        return 0
    elif x == 1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        err_amp = 1.0 + _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - abs(x)))
        sq_term = _sqrt(x - 1.0) * _sqrt(x + 1.0)
        ln_term = _log(x + sq_term)
        den = _sqrt(sq_term)
        carg_val = lambda_ * ln_term
        carg_err = 4.440892098500626e-16 * abs(carg_val)
        cos_result = gsl_sf_result_struct()
        stat_cos = gsl_sf_cos_err_e(carg_val, carg_err, cos_result)
        result.val = (0.7978845608028654 / den if den else _fdiv(0.7978845608028654, den)) * cos_result.val
        result.err = (err_amp * 0.7978845608028654 / den if den else _fdiv(err_amp * 0.7978845608028654, den)) * cos_result.err
        result.err += 8.881784197001252e-16 * abs(result.val)
        return stat_cos

def gsl_sf_conicalP_mhalf_e(lambda_, x, result):
    if x <= -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 1.0:
        ac = _acos(x)
        den = _sqrt(_sqrt(1.0 - x) * _sqrt(1.0 + x))
        arg = ac * lambda_
        err_amp = 1.0 + _fdiv(1.0, 2.220446049250313e-16 + abs(1.0 - abs(x)))
        if abs(arg) < 1.4901161193847656e-08:
            result.val = (0.7978845608028654 / den if den else _fdiv(0.7978845608028654, den)) * ac
            result.err = 4.440892098500626e-16 * abs(result.val)
            result.err *= err_amp
        else:
            result.val = _fdiv(0.7978845608028654, den * lambda_) * _sinh(arg)
            result.err = 2.220446049250313e-16 * (abs(arg) + 1.0) * abs(result.val)
            result.err *= err_amp
            result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x == 1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        sq_term = _sqrt(x - 1.0) * _sqrt(x + 1.0)
        ln_term = _log(x + sq_term)
        den = _sqrt(sq_term)
        arg_val = lambda_ * ln_term
        arg_err = 4.440892098500626e-16 * abs(arg_val)
        if arg_val < 1.4901161193847656e-08:
            result.val = (0.7978845608028654 / den if den else _fdiv(0.7978845608028654, den)) * ln_term
            result.err = 4.440892098500626e-16 * abs(result.val)
            return 0
        else:
            sin_result = gsl_sf_result_struct()
            stat_sin = gsl_sf_sin_err_e(arg_val, arg_err, sin_result)
            result.val = _fdiv(0.7978845608028654, den * lambda_) * sin_result.val
            result.err = _fdiv(0.7978845608028654, abs(den * lambda_)) * sin_result.err
            result.err += 6.661338147750939e-16 * abs(result.val)
            return stat_sin

def gsl_sf_conicalP_sph_reg_e(l, lambda_, x, result):
    if x <= -1.0 or l < -1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif l == -1:
        return gsl_sf_conicalP_half_e(lambda_, x, result)
    elif l == 0:
        return gsl_sf_conicalP_mhalf_e(lambda_, x, result)
    elif x == 1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x < 0.0:
        c = _fdiv(1.0, _sqrt(1.0 - x * x))
        r_Pellm1 = gsl_sf_result_struct()
        r_Pell = gsl_sf_result_struct()
        stat_0 = gsl_sf_conicalP_half_e(lambda_, x, r_Pellm1)
        stat_1 = gsl_sf_conicalP_mhalf_e(lambda_, x, r_Pell)
        stat_P = stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
        Pellm1 = r_Pellm1.val
        Pell = r_Pell.val
        for ell in range(l):
            d = (ell + 1.0) * (ell + 1.0) + lambda_ * lambda_
            Pellp1 = (Pellm1 - (2.0 * ell + 1.0) * c * x * Pell) / d if d else _fdiv(Pellm1 - (2.0 * ell + 1.0) * c * x * Pell, d)
            Pellm1 = Pell
            Pell = Pellp1
        result.val = Pell
        result.err = (0.5 * l + 1.0) * 2.220446049250313e-16 * abs(Pell)
        result.err += 2.220446049250313e-16 * l * abs(result.val)
        return stat_P
    elif x < 1.0:
        xi = _fdiv(x, _sqrt(1.0 - x) * _sqrt(1.0 + x))
        rat = gsl_sf_result_struct()
        Phf = gsl_sf_result_struct()
        stat_CF1 = conicalP_negmu_xlt1_CF1(0.5, l, lambda_, x, rat)
        stat_Phf = gsl_sf_conicalP_half_e(lambda_, x, Phf)
        Pellp1 = rat.val * 1.4916681462400413e-154
        Pell = 1.4916681462400413e-154
        for ell in range(l, 0 - 1, -1):
            d = (ell + 1.0) * (ell + 1.0) + lambda_ * lambda_
            Pellm1 = (2.0 * ell + 1.0) * xi * Pell + d * Pellp1
            Pellp1 = Pell
            Pell = Pellm1
        result.val = 1.4916681462400413e-154 * Phf.val / Pell if Pell else _fdiv(1.4916681462400413e-154 * Phf.val, Pell)
        result.err = _fdiv(1.4916681462400413e-154 * Phf.err, abs(Pell))
        result.err += abs(rat.err / rat.val if rat.val else _fdiv(rat.err, rat.val)) * (l + 1.0) * abs(result.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_Phf if stat_Phf != 0 else stat_CF1 if stat_CF1 != 0 else 0
    elif x == 1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        xi = _fdiv(x, _sqrt((x - 1.0) * (x + 1.0)))
        rat = gsl_sf_result_struct()
        stat_CF1 = conicalP_negmu_xgt1_CF1(0.5, l, lambda_, x, rat)
        Pellp1 = rat.val * 1.4916681462400413e-154
        Pell = 1.4916681462400413e-154
        for ell in range(l, 0 - 1, -1):
            d = (ell + 1.0) * (ell + 1.0) + lambda_ * lambda_
            Pellm1 = (2.0 * ell + 1.0) * xi * Pell - d * Pellp1
            Pellp1 = Pell
            Pell = Pellm1
        if abs(Pell) > abs(Pellp1):
            Phf = gsl_sf_result_struct()
            stat_P = gsl_sf_conicalP_half_e(lambda_, x, Phf)
            result.val = 1.4916681462400413e-154 * Phf.val / Pell if Pell else _fdiv(1.4916681462400413e-154 * Phf.val, Pell)
            result.err = _fdiv(2.983336292480083e-154 * Phf.err, abs(Pell))
            result.err += 2.0 * abs(rat.err / rat.val if rat.val else _fdiv(rat.err, rat.val)) * (l + 1.0) * abs(result.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
        else:
            Pmhf = gsl_sf_result_struct()
            stat_P = gsl_sf_conicalP_mhalf_e(lambda_, x, Pmhf)
            result.val = 1.4916681462400413e-154 * Pmhf.val / Pellp1 if Pellp1 else _fdiv(1.4916681462400413e-154 * Pmhf.val, Pellp1)
            result.err = _fdiv(2.983336292480083e-154 * Pmhf.err, abs(Pellp1))
            result.err += 2.0 * abs(rat.err / rat.val if rat.val else _fdiv(rat.err, rat.val)) * (l + 1.0) * abs(result.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_P if stat_P != 0 else stat_CF1 if stat_CF1 != 0 else 0

def gsl_sf_conicalP_cyl_reg_e(m, lambda_, x, result):
    if x <= -1.0 or m < -1:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif m == -1:
        return gsl_sf_conicalP_1_e(lambda_, x, result)
    elif m == 0:
        return gsl_sf_conicalP_0_e(lambda_, x, result)
    elif x == 1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x < 0.0:
        c = _fdiv(1.0, _sqrt(1.0 - x * x))
        r_Pkm1 = gsl_sf_result_struct()
        r_Pk = gsl_sf_result_struct()
        stat_0 = gsl_sf_conicalP_1_e(lambda_, x, r_Pkm1)
        stat_1 = gsl_sf_conicalP_0_e(lambda_, x, r_Pk)
        stat_P = stat_0 if stat_0 != 0 else stat_1 if stat_1 != 0 else 0
        Pkm1 = r_Pkm1.val
        Pk = r_Pk.val
        for k in range(m):
            d = (k + 0.5) * (k + 0.5) + lambda_ * lambda_
            Pkp1 = (Pkm1 - 2.0 * k * c * x * Pk) / d if d else _fdiv(Pkm1 - 2.0 * k * c * x * Pk, d)
            Pkm1 = Pk
            Pk = Pkp1
        result.val = Pk
        result.err = (m + 2.0) * 2.220446049250313e-16 * abs(Pk)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_P
    elif x < 1.0:
        xi = _fdiv(x, _sqrt(1.0 - x) * _sqrt(1.0 + x))
        rat = gsl_sf_result_struct()
        P0 = gsl_sf_result_struct()
        stat_CF1 = conicalP_negmu_xlt1_CF1(0.0, m, lambda_, x, rat)
        stat_P0 = gsl_sf_conicalP_0_e(lambda_, x, P0)
        Pkp1 = rat.val * 1.4916681462400413e-154
        Pk = 1.4916681462400413e-154
        for k in range(m, 0, -1):
            d = (k + 0.5) * (k + 0.5) + lambda_ * lambda_
            Pkm1 = 2.0 * k * xi * Pk + d * Pkp1
            Pkp1 = Pk
            Pk = Pkm1
        result.val = 1.4916681462400413e-154 * P0.val / Pk if Pk else _fdiv(1.4916681462400413e-154 * P0.val, Pk)
        result.err = _fdiv(2.983336292480083e-154 * P0.err, abs(Pk))
        result.err += 2.0 * abs(rat.err / rat.val if rat.val else _fdiv(rat.err, rat.val)) * (m + 1.0) * abs(result.val)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_P0 if stat_P0 != 0 else stat_CF1 if stat_CF1 != 0 else 0
    elif x == 1.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    else:
        xi = _fdiv(x, _sqrt((x - 1.0) * (x + 1.0)))
        rat = gsl_sf_result_struct()
        stat_CF1 = conicalP_negmu_xgt1_CF1(0.0, m, lambda_, x, rat)
        Pkp1 = rat.val * 1.4916681462400413e-154
        Pk = 1.4916681462400413e-154
        for k in range(m, -1, -1):
            d = (k + 0.5) * (k + 0.5) + lambda_ * lambda_
            Pkm1 = 2.0 * k * xi * Pk - d * Pkp1
            Pkp1 = Pk
            Pk = Pkm1
        if abs(Pk) > abs(Pkp1):
            P1 = gsl_sf_result_struct()
            stat_P = gsl_sf_conicalP_1_e(lambda_, x, P1)
            result.val = 1.4916681462400413e-154 * P1.val / Pk if Pk else _fdiv(1.4916681462400413e-154 * P1.val, Pk)
            result.err = _fdiv(2.983336292480083e-154 * P1.err, abs(Pk))
            result.err += 2.0 * abs(rat.err / rat.val if rat.val else _fdiv(rat.err, rat.val)) * (m + 2.0) * abs(result.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
        else:
            P0 = gsl_sf_result_struct()
            stat_P = gsl_sf_conicalP_0_e(lambda_, x, P0)
            result.val = 1.4916681462400413e-154 * P0.val / Pkp1 if Pkp1 else _fdiv(1.4916681462400413e-154 * P0.val, Pkp1)
            result.err = _fdiv(2.983336292480083e-154 * P0.err, abs(Pkp1))
            result.err += 2.0 * abs(rat.err / rat.val if rat.val else _fdiv(rat.err, rat.val)) * (m + 2.0) * abs(result.val)
            result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_P if stat_P != 0 else stat_CF1 if stat_CF1 != 0 else 0

def gsl_sf_conicalP_0(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_conicalP_0_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_conicalP_0_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_conicalP_1(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_conicalP_1_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_conicalP_1_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_conicalP_half(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_conicalP_half_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_conicalP_half_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_conicalP_mhalf(lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_conicalP_mhalf_e(lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_conicalP_mhalf_e(lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_conicalP_sph_reg(l, lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_conicalP_sph_reg_e(l, lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_conicalP_sph_reg_e(l, lambda, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_conicalP_cyl_reg(m, lambda_, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_conicalP_cyl_reg_e(m, lambda_, x, result)
    if status != 0:
        gsl_error('gsl_sf_conicalP_cyl_reg_e(m, lambda, x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.bessel_I0 import gsl_sf_bessel_I0_scaled_e
from ..specfunc.bessel_I1 import gsl_sf_bessel_I1_scaled_e
from ..specfunc.bessel_Inu import gsl_sf_bessel_Inu_e
from ..specfunc.bessel_J0 import gsl_sf_bessel_J0_e
from ..specfunc.bessel_J1 import gsl_sf_bessel_J1_e
from ..specfunc.bessel_Jnu import gsl_sf_bessel_Jnu_e
from ..specfunc.trig_.sin_cos import gsl_sf_cos_e, gsl_sf_cos_err_e, gsl_sf_sin_err_e
from ..specfunc.ellint import gsl_sf_ellint_Ecomp_e, gsl_sf_ellint_Kcomp_e
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_e, gsl_sf_exp_mult_err_e
from ..specfunc.hyperg_.hyperg_2F1 import gsl_sf_hyperg_2F1_conj_e
from ..specfunc.gamma import gsl_sf_lngamma_complex_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ..specfunc.trig import gsl_sf_lnsinh_e
