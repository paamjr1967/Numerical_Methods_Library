"""Translated from specfunc/bessel.c of the GNU Scientific Library 2.9.
Copyright (C) 1996,1997,1998,1999,2000,2001,2002,2003 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _cos, _fdiv, _floor, _hypot, _int, _log, _nan, _pow, _sin, _sqrt
from .._types import gsl_sf_result_struct

def debye_u1(tpow):
    tpow_b, tpow_o = tpow or _N
    return (3.0 * tpow_b[tpow_o + 1] - 5.0 * tpow_b[tpow_o + 3]) / 24.0

def debye_u2(tpow):
    tpow_b, tpow_o = tpow or _N
    return (81.0 * tpow_b[tpow_o + 2] - 462.0 * tpow_b[tpow_o + 4] + 385.0 * tpow_b[tpow_o + 6]) / 1152.0

def debye_u3(tpow):
    tpow_b, tpow_o = tpow or _N
    return (30375.0 * tpow_b[tpow_o + 3] - 369603.0 * tpow_b[tpow_o + 5] + 765765.0 * tpow_b[tpow_o + 7] - 425425.0 * tpow_b[tpow_o + 9]) / 414720.0

def debye_u4(tpow):
    tpow_b, tpow_o = tpow or _N
    return (4465125.0 * tpow_b[tpow_o + 4] - 94121676.0 * tpow_b[tpow_o + 6] + 349922430.0 * tpow_b[tpow_o + 8] - 446185740.0 * tpow_b[tpow_o + 10] + 185910725.0 * tpow_b[tpow_o + 12]) / 39813120.0

def debye_u5(tpow):
    tpow_b, tpow_o = tpow or _N
    return (1519035525.0 * tpow_b[tpow_o + 5] - 49286948607.0 * tpow_b[tpow_o + 7] + 284499769554.0 * tpow_b[tpow_o + 9] - 614135872350.0 * tpow_b[tpow_o + 11] + 566098157625.0 * tpow_b[tpow_o + 13] - 188699385875.0 * tpow_b[tpow_o + 15]) / 6688604160.0

def gsl_sf_bessel_IJ_taylor_e(nu, x, sign, kmax, threshold, result):
    if nu < 0.0 or x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        if nu == 0.0:
            result.val = 1.0
            result.err = 0.0
        else:
            result.val = 0.0
            result.err = 0.0
        return 0
    else:
        prefactor = gsl_sf_result_struct()
        sum = gsl_sf_result_struct()
        if nu == 0.0:
            prefactor.val = 1.0
            prefactor.err = 0.0
            stat_pre = 0
        elif nu < 2147483646.0:
            N = _int(_floor(nu + 0.5))
            f = nu - N
            poch_factor = gsl_sf_result_struct()
            tc_factor = gsl_sf_result_struct()
            stat_poch = gsl_sf_poch_e(N + 1.0, f, poch_factor)
            stat_tc = gsl_sf_taylorcoeff_e(N, 0.5 * x, tc_factor)
            p = _pow(0.5 * x, f)
            prefactor.val = tc_factor.val * p / poch_factor.val if poch_factor.val else _fdiv(tc_factor.val * p, poch_factor.val)
            prefactor.err = tc_factor.err * p / poch_factor.val if poch_factor.val else _fdiv(tc_factor.err * p, poch_factor.val)
            prefactor.err += (abs(prefactor.val) / poch_factor.val if poch_factor.val else _fdiv(abs(prefactor.val), poch_factor.val)) * poch_factor.err
            prefactor.err += 4.440892098500626e-16 * abs(prefactor.val)
            stat_pre = stat_tc if stat_tc != 0 else stat_poch if stat_poch != 0 else 0
        else:
            lg = gsl_sf_result_struct()
            stat_lg = gsl_sf_lngamma_e(nu + 1.0, lg)
            term1 = nu * _log(0.5 * x)
            term2 = lg.val
            ln_pre = term1 - term2
            ln_pre_err = 2.220446049250313e-16 * (abs(term1) + abs(term2)) + lg.err
            stat_ex = gsl_sf_exp_err_e(ln_pre, ln_pre_err, prefactor)
            stat_pre = stat_ex if stat_ex != 0 else stat_lg if stat_lg != 0 else 0
        y = sign * 0.25 * x * x
        sumk = 1.0
        term = 1.0
        for k in range(1, kmax + 1):
            term *= _fdiv(y, (nu + k) * k)
            sumk += term
            if abs(term / sumk if sumk else _fdiv(term, sumk)) < threshold:
                break
        else:
            k = max(1, kmax + 1)
        sum.val = sumk
        sum.err = threshold * abs(sumk)
        stat_sum = 11 if k >= kmax else 0
        stat_mul = gsl_sf_multiply_err_e(prefactor.val, prefactor.err, sum.val, sum.err, result)
        return stat_mul if stat_mul != 0 else stat_pre if stat_pre != 0 else stat_sum if stat_sum != 0 else 0

def gsl_sf_bessel_Jnu_asympx_e(nu, x, result):
    mu = 4.0 * nu * nu
    chi = x - (0.5 * nu + 0.25) * 3.141592653589793
    P = 0.0
    Q = 0.0
    k = 0.0
    t = 1.0
    while True:
        t *= 1.0 if k == 0.0 else _fdiv(-(mu - (2.0 * k - 1.0) * (2.0 * k - 1.0)), k * (8.0 * x))
        convP = abs(t) < 2.220446049250313e-16 * abs(P)
        P += t
        k += 1
        t *= _fdiv(mu - (2.0 * k - 1.0) * (2.0 * k - 1.0), k * (8.0 * x))
        convQ = abs(t) < 2.220446049250313e-16 * abs(Q)
        Q += t
        if (convP and convQ) and k > nu / 2.0:
            break
        k += 1
        if not k < 1000.0:
            break
    pre = _sqrt(_fdiv(2.0, 3.141592653589793 * x))
    c = _cos(chi)
    s = _sin(chi)
    result.val = pre * (c * P - s * Q)
    result.err = pre * 2.220446049250313e-16 * (abs(c * P) + abs(s * Q) + abs(t)) * (1.0 + abs(x))
    return 0

def gsl_sf_bessel_Ynu_asympx_e(nu, x, result):
    ampl = [0.0]
    theta = [0.0]
    alpha = x
    beta = -0.5 * nu * 3.141592653589793
    stat_a = gsl_sf_bessel_asymp_Mnu_e(nu, x, (ampl, 0))
    stat_t = gsl_sf_bessel_asymp_thetanu_corr_e(nu, x, (theta, 0))
    sin_alpha = _sin(alpha)
    cos_alpha = _cos(alpha)
    sin_chi = _sin(beta + theta[0])
    cos_chi = _cos(beta + theta[0])
    sin_term = sin_alpha * cos_chi + sin_chi * cos_alpha
    sin_term_mag = abs(sin_alpha * cos_chi) + abs(sin_chi * cos_alpha)
    result.val = ampl[0] * sin_term
    result.err = abs(ampl[0]) * 2.220446049250313e-16 * sin_term_mag
    result.err += abs(result.val) * 2.0 * 2.220446049250313e-16
    if abs(alpha) > 4503599627370496.0:
        result.err *= 0.5 * abs(alpha)
    elif abs(alpha) > 67108864.0:
        result.err *= 256.0 * abs(alpha) * 1.4901161193847656e-08
    return stat_t if stat_t != 0 else stat_a if stat_a != 0 else 0

def gsl_sf_bessel_Inu_scaled_asympx_e(nu, x, result):
    mu = 4.0 * nu * nu
    mum1 = mu - 1.0
    mum9 = mu - 9.0
    pre = _fdiv(1.0, _sqrt(6.283185307179586 * x))
    r = mu / x if x else _fdiv(mu, x)
    result.val = pre * (1.0 - _fdiv(mum1, 8.0 * x) + _fdiv(mum1 * mum9, 128.0 * x * x))
    result.err = 4.440892098500626e-16 * abs(result.val) + pre * abs(0.1 * r * r * r)
    return 0

def gsl_sf_bessel_Knu_scaled_asympx_e(nu, x, result):
    mu = 4.0 * nu * nu
    mum1 = mu - 1.0
    mum9 = mu - 9.0
    pre = _sqrt(_fdiv(3.141592653589793, 2.0 * x))
    r = nu / x if x else _fdiv(nu, x)
    result.val = pre * (1.0 + _fdiv(mum1, 8.0 * x) + _fdiv(mum1 * mum9, 128.0 * x * x))
    result.err = 4.440892098500626e-16 * abs(result.val) + pre * abs(0.1 * r * r * r)
    return 0

def gsl_sf_bessel_Inu_scaled_asymp_unif_e(nu, x, result):
    z = x / nu if nu else _fdiv(x, nu)
    root_term = _hypot(1.0, z)
    pre = _fdiv(1.0, _sqrt(6.283185307179586 * nu * root_term))
    eta = root_term + _log(_fdiv(z, 1.0 + root_term))
    ex_arg = nu * (-z + eta) if z < 165140.3718518207 else (-0.5 * nu / z if z else _fdiv(-0.5 * nu, z)) * (1.0 - _fdiv(1.0, 12.0 * z * z))
    ex_result = gsl_sf_result_struct()
    stat_ex = gsl_sf_exp_e(ex_arg, ex_result)
    if stat_ex == 0:
        t = 1.0 / root_term if root_term else _fdiv(1.0, root_term)
        tpow = [0.0] * 16
        tpow[0] = 1.0
        for i in range(1, 16):
            tpow[i] = t * tpow[i - 1]
        sum = 1.0 + (debye_u1((tpow, 0)) / nu if nu else _fdiv(debye_u1((tpow, 0)), nu)) + _fdiv(debye_u2((tpow, 0)), nu * nu) + _fdiv(debye_u3((tpow, 0)), nu * nu * nu) + _fdiv(debye_u4((tpow, 0)), nu * nu * nu * nu) + _fdiv(debye_u5((tpow, 0)), nu * nu * nu * nu * nu)
        result.val = pre * ex_result.val * sum
        result.err = _fdiv(pre * ex_result.val, nu * nu * nu * nu * nu * nu)
        result.err += pre * ex_result.err * abs(sum)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = 0.0
        result.err = 0.0
        return stat_ex

def gsl_sf_bessel_Knu_scaled_asymp_unif_e(nu, x, result):
    z = x / nu if nu else _fdiv(x, nu)
    root_term = _hypot(1.0, z)
    pre = _sqrt(_fdiv(3.141592653589793, 2.0 * nu * root_term))
    eta = root_term + _log(_fdiv(z, 1.0 + root_term))
    ex_arg = nu * (z - eta) if z < 165140.3718518207 else (0.5 * nu / z if z else _fdiv(0.5 * nu, z)) * (1.0 + _fdiv(1.0, 12.0 * z * z))
    ex_result = gsl_sf_result_struct()
    stat_ex = gsl_sf_exp_e(ex_arg, ex_result)
    if stat_ex == 0:
        t = 1.0 / root_term if root_term else _fdiv(1.0, root_term)
        tpow = [0.0] * 16
        tpow[0] = 1.0
        for i in range(1, 16):
            tpow[i] = t * tpow[i - 1]
        sum = 1.0 - (debye_u1((tpow, 0)) / nu if nu else _fdiv(debye_u1((tpow, 0)), nu)) + _fdiv(debye_u2((tpow, 0)), nu * nu) - _fdiv(debye_u3((tpow, 0)), nu * nu * nu) + _fdiv(debye_u4((tpow, 0)), nu * nu * nu * nu) - _fdiv(debye_u5((tpow, 0)), nu * nu * nu * nu * nu)
        result.val = pre * ex_result.val * sum
        result.err = pre * ex_result.err * abs(sum)
        result.err += _fdiv(pre * ex_result.val, nu * nu * nu * nu * nu * nu)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        result.val = 0.0
        result.err = 0.0
        return stat_ex

def gsl_sf_bessel_JY_mu_restricted(mu, x, Jmu, Jmup1, Ymu, Ymup1):
    if x < 0.0 or abs(mu) > 0.5:
        Jmu.val = 0.0
        Jmu.err = 0.0
        Jmup1.val = 0.0
        Jmup1.err = 0.0
        Ymu.val = 0.0
        Ymu.err = 0.0
        Ymup1.val = 0.0
        Ymup1.err = 0.0
        gsl_error('error', 1)
        return 1
    elif x == 0.0:
        if mu == 0.0:
            Jmu.val = 1.0
            Jmu.err = 0.0
        else:
            Jmu.val = 0.0
            Jmu.err = 0.0
        Jmup1.val = 0.0
        Jmup1.err = 0.0
        Ymu.val = 0.0
        Ymu.err = 0.0
        Ymup1.val = 0.0
        Ymup1.err = 0.0
        gsl_error('error', 1)
        return 1
    elif x < 2.0:
        Jmup2 = gsl_sf_result_struct()
        stat_J1 = gsl_sf_bessel_IJ_taylor_e(mu + 1.0, x, -1, 100, 2.220446049250313e-16, Jmup1)
        stat_J2 = gsl_sf_bessel_IJ_taylor_e(mu + 2.0, x, -1, 100, 2.220446049250313e-16, Jmup2)
        c = 2.0 * (mu + 1.0) / x if x else _fdiv(2.0 * (mu + 1.0), x)
        Jmu.val = c * Jmup1.val - Jmup2.val
        Jmu.err = c * Jmup1.err + Jmup2.err
        Jmu.err += 4.440892098500626e-16 * abs(Jmu.val)
        stat_J = stat_J1 if stat_J1 != 0 else stat_J2 if stat_J2 != 0 else 0
        stat_Y = gsl_sf_bessel_Y_temme(mu, x, Ymu, Ymup1)
        return stat_J if stat_J != 0 else stat_Y if stat_Y != 0 else 0
    elif x < 1000.0:
        P = [0.0]
        Q = [0.0]
        J_ratio = [0.0]
        J_sgn = [0.0]
        stat_CF1 = gsl_sf_bessel_J_CF1(mu, x, (J_ratio, 0), (J_sgn, 0))
        stat_CF2 = gsl_sf_bessel_JY_steed_CF2(mu, x, (P, 0), (Q, 0))
        Jprime_J_ratio = (mu / x if x else _fdiv(mu, x)) - J_ratio[0]
        gamma = (P[0] - Jprime_J_ratio) / Q[0] if Q[0] else _fdiv(P[0] - Jprime_J_ratio, Q[0])
        Jmu.val = J_sgn[0] * _sqrt(_fdiv(_fdiv(2.0, 3.141592653589793 * x), Q[0] + gamma * (P[0] - Jprime_J_ratio)))
        Jmu.err = 8.881784197001252e-16 * abs(Jmu.val)
        Jmup1.val = J_ratio[0] * Jmu.val
        Jmup1.err = abs(J_ratio[0]) * Jmu.err
        Ymu.val = gamma * Jmu.val
        Ymu.err = abs(gamma) * Jmu.err
        Ymup1.val = Ymu.val * ((mu / x if x else _fdiv(mu, x)) - P[0] - (Q[0] / gamma if gamma else _fdiv(Q[0], gamma)))
        Ymup1.err = Ymu.err * abs((mu / x if x else _fdiv(mu, x)) - P[0] - (Q[0] / gamma if gamma else _fdiv(Q[0], gamma))) + 8.881784197001252e-16 * abs(Ymup1.val)
        return stat_CF1 if stat_CF1 != 0 else stat_CF2 if stat_CF2 != 0 else 0
    else:
        stat_J0 = gsl_sf_bessel_Jnu_asympx_e(mu, x, Jmu)
        stat_J1 = gsl_sf_bessel_Jnu_asympx_e(mu + 1.0, x, Jmup1)
        stat_Y0 = gsl_sf_bessel_Ynu_asympx_e(mu, x, Ymu)
        stat_Y1 = gsl_sf_bessel_Ynu_asympx_e(mu + 1.0, x, Ymup1)
        stat_J = stat_J0 if stat_J0 != 0 else stat_J1 if stat_J1 != 0 else 0
        stat_Y = stat_Y0 if stat_Y0 != 0 else stat_Y1 if stat_Y1 != 0 else 0
        return stat_J if stat_J != 0 else stat_Y if stat_Y != 0 else 0

def gsl_sf_bessel_J_CF1(nu, x, ratio, sgn):
    RECUR_BIG = 1.3407807929942596e+154
    RECUR_SMALL = 1.4916681462400413e-154
    maxiter = 10000
    n = 1
    Anm2 = 1.0
    Bnm2 = 0.0
    Anm1 = 0.0
    Bnm1 = 1.0
    a1 = _fdiv(x, 2.0 * (nu + 1.0))
    An = Anm1 + a1 * Anm2
    Bn = Bnm1 + a1 * Bnm2
    fn = An / Bn if Bn else _fdiv(An, Bn)
    dn = a1
    s = 1.0
    while n < maxiter:
        n += 1
        Anm2 = Anm1
        Bnm2 = Bnm1
        Anm1 = An
        Bnm1 = Bn
        an = _fdiv(-x * x, 4.0 * (nu + n - 1.0) * (nu + n))
        An = Anm1 + an * Anm2
        Bn = Bnm1 + an * Bnm2
        if abs(An) > RECUR_BIG or abs(Bn) > RECUR_BIG:
            An = An / RECUR_BIG if RECUR_BIG else _fdiv(An, RECUR_BIG)
            Bn = Bn / RECUR_BIG if RECUR_BIG else _fdiv(Bn, RECUR_BIG)
            Anm1 = Anm1 / RECUR_BIG if RECUR_BIG else _fdiv(Anm1, RECUR_BIG)
            Bnm1 = Bnm1 / RECUR_BIG if RECUR_BIG else _fdiv(Bnm1, RECUR_BIG)
            Anm2 = Anm2 / RECUR_BIG if RECUR_BIG else _fdiv(Anm2, RECUR_BIG)
        elif abs(An) < RECUR_SMALL or abs(Bn) < RECUR_SMALL:
            An = An / RECUR_SMALL if RECUR_SMALL else _fdiv(An, RECUR_SMALL)
            Bn = Bn / RECUR_SMALL if RECUR_SMALL else _fdiv(Bn, RECUR_SMALL)
            Anm1 = Anm1 / RECUR_SMALL if RECUR_SMALL else _fdiv(Anm1, RECUR_SMALL)
            Bnm1 = Bnm1 / RECUR_SMALL if RECUR_SMALL else _fdiv(Bnm1, RECUR_SMALL)
            Anm2 = Anm2 / RECUR_SMALL if RECUR_SMALL else _fdiv(Anm2, RECUR_SMALL)
            Bnm2 = Bnm2 / RECUR_SMALL if RECUR_SMALL else _fdiv(Bnm2, RECUR_SMALL)
        old_fn = fn
        fn = An / Bn if Bn else _fdiv(An, Bn)
        del_ = old_fn / fn if fn else _fdiv(old_fn, fn)
        dn = _fdiv(1.0, (2.0 * (nu + n) / x if x else _fdiv(2.0 * (nu + n), x)) - dn)
        if dn < 0.0:
            s = -s
        if abs(del_ - 1.0) < 4.440892098500626e-16:
            break
    ratio[0][ratio[1]] = fn
    sgn[0][sgn[1]] = s
    if n >= maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_bessel_I_CF1_ser(nu, x, ratio):
    maxk = 20000
    tk = 1.0
    sum = 1.0
    rhok = 0.0
    for k in range(1, maxk):
        ak = _fdiv(0.25 * _fdiv(x, nu + k) * x, nu + k + 1.0)
        rhok = _fdiv(-ak * (1.0 + rhok), 1.0 + ak * (1.0 + rhok))
        tk *= rhok
        sum += tk
        if abs(tk / sum if sum else _fdiv(tk, sum)) < 2.220446049250313e-16:
            break
    else:
        k = max(1, maxk)
    ratio[0][ratio[1]] = _fdiv(x, 2.0 * (nu + 1.0)) * sum
    if k == maxk:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_bessel_JY_steed_CF2(nu, x, P, Q):
    max_iter = 10000
    SMALL = 1e-100
    i = 1
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    a = 0.25 - nu * nu
    p = -0.5 * x_inv
    q = 1.0
    br = 2.0 * x
    bi = 2.0
    fact = _fdiv(a * x_inv, p * p + q * q)
    cr = br + q * fact
    ci = bi + p * fact
    den = br * br + bi * bi
    dr = br / den if den else _fdiv(br, den)
    di = -bi / den if den else _fdiv(-bi, den)
    dlr = cr * dr - ci * di
    dli = cr * di + ci * dr
    temp = p * dlr - q * dli
    q = p * dli + q * dlr
    p = temp
    for i in range(2, max_iter + 1):
        a += 2 * (i - 1)
        bi += 2.0
        dr = a * dr + br
        di = a * di + bi
        if abs(dr) + abs(di) < SMALL:
            dr = SMALL
        fact = _fdiv(a, cr * cr + ci * ci)
        cr = br + cr * fact
        ci = bi - ci * fact
        if abs(cr) + abs(ci) < SMALL:
            cr = SMALL
        den = dr * dr + di * di
        dr = dr / den if den else _fdiv(dr, den)
        di = _fdiv(di, -den)
        dlr = cr * dr - ci * di
        dli = cr * di + ci * dr
        temp = p * dlr - q * dli
        q = p * dli + q * dlr
        p = temp
        if abs(dlr - 1.0) + abs(dli) < 2.220446049250313e-16:
            break
    else:
        i = max(2, max_iter + 1)
    P[0][P[1]] = p
    Q[0][Q[1]] = q
    if i == max_iter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_bessel_K_scaled_steed_temme_CF2(nu, x, K_nu, K_nup1, Kp_nu):
    maxiter = 10000
    i = 1
    bi = 2.0 * (1.0 + x)
    di = 1.0 / bi if bi else _fdiv(1.0, bi)
    delhi = di
    hi = di
    qi = 0.0
    qip1 = 1.0
    ai = -(0.25 - nu * nu)
    a1 = ai
    ci = -ai
    Qi = -ai
    s = 1.0 + Qi * delhi
    for i in range(2, maxiter + 1):
        ai -= 2.0 * (i - 1)
        ci = -ai * ci / i if i else _fdiv(-ai * ci, i)
        tmp = (qi - bi * qip1) / ai if ai else _fdiv(qi - bi * qip1, ai)
        qi = qip1
        qip1 = tmp
        Qi += ci * qip1
        bi += 2.0
        di = _fdiv(1.0, bi + ai * di)
        delhi = (bi * di - 1.0) * delhi
        hi += delhi
        dels = Qi * delhi
        s += dels
        if abs(dels / s if s else _fdiv(dels, s)) < 2.220446049250313e-16:
            break
    else:
        i = max(2, maxiter + 1)
    hi *= -a1
    K_nu[0][K_nu[1]] = _sqrt(_fdiv(3.141592653589793, 2.0 * x)) / s if s else _fdiv(_sqrt(_fdiv(3.141592653589793, 2.0 * x)), s)
    K_nup1[0][K_nup1[1]] = K_nu[0][K_nu[1]] * (nu + x + 0.5 - hi) / x if x else _fdiv(K_nu[0][K_nu[1]] * (nu + x + 0.5 - hi), x)
    Kp_nu[0][Kp_nu[1]] = -K_nup1[0][K_nup1[1]] + (nu / x if x else _fdiv(nu, x)) * K_nu[0][K_nu[1]]
    if i == maxiter:
        gsl_error('error', 11)
        return 11
    else:
        return 0

def gsl_sf_bessel_cos_pi4_e(y, eps, result):
    sy = _sin(y)
    cy = _cos(y)
    s = sy + cy
    d = sy - cy
    abs_sum = abs(cy) + abs(sy)
    if abs(eps) < 0.000740095979741405:
        e2 = eps * eps
        seps = eps * (1.0 - e2 / 6.0 * (1.0 - e2 / 20.0))
        ceps = 1.0 - e2 / 2.0 * (1.0 - e2 / 12.0)
    else:
        seps = _sin(eps)
        ceps = _cos(eps)
    result.val = (ceps * s - seps * d) / 1.4142135623730951
    result.err = 4.440892098500626e-16 * (abs(ceps) + abs(seps)) * abs_sum / 1.4142135623730951
    if y > 4503599627370496.0:
        result.err *= 0.5 * y
    elif y > 67108864.0:
        result.err *= 256.0 * y * 1.4901161193847656e-08
    return 0

def gsl_sf_bessel_sin_pi4_e(y, eps, result):
    sy = _sin(y)
    cy = _cos(y)
    s = sy + cy
    d = sy - cy
    abs_sum = abs(cy) + abs(sy)
    if abs(eps) < 0.000740095979741405:
        e2 = eps * eps
        seps = eps * (1.0 - e2 / 6.0 * (1.0 - e2 / 20.0))
        ceps = 1.0 - e2 / 2.0 * (1.0 - e2 / 12.0)
    else:
        seps = _sin(eps)
        ceps = _cos(eps)
    result.val = (ceps * d + seps * s) / 1.4142135623730951
    result.err = 4.440892098500626e-16 * (abs(ceps) + abs(seps)) * abs_sum / 1.4142135623730951
    if y > 4503599627370496.0:
        result.err *= 0.5 * y
    elif y > 67108864.0:
        result.err *= 256.0 * y * 1.4901161193847656e-08
    return 0
from .._err import gsl_error
from ..specfunc.bessel_temme import gsl_sf_bessel_Y_temme
from ..specfunc.bessel_amp_phase import gsl_sf_bessel_asymp_Mnu_e, gsl_sf_bessel_asymp_thetanu_corr_e
from ..specfunc.exp import gsl_sf_exp_e, gsl_sf_exp_err_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ..specfunc.elementary import gsl_sf_multiply_err_e
from ..specfunc.poch import gsl_sf_poch_e
from ..specfunc.gamma_.gamma import gsl_sf_taylorcoeff_e
