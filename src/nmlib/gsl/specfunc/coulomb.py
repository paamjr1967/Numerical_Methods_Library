"""Translated from specfunc/coulomb.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _atan, _atan2, _ceil, _cos, _exp, _fdiv, _hypot, _inf, _int, _log, _nan, _pow, _sin, _sqrt, _tan, _tanh
from .._types import gsl_sf_result_struct

def C0sq(eta):
    twopieta = 6.283185307179586 * eta
    if abs(eta) < 2.220446049250313e-16:
        return 1.0
    elif twopieta > 709.782712893384:
        return 0.0
    else:
        scale = gsl_sf_result_struct()
        gsl_sf_expm1_e(twopieta, scale)
        return twopieta / scale.val if scale.val else _fdiv(twopieta, scale.val)

def CLeta(L, eta, result):
    ln1 = gsl_sf_result_struct()
    ln2 = gsl_sf_result_struct()
    sgn = 1.0
    if abs(_fdiv(eta, L + 1.0)) < 2.220446049250313e-16:
        gsl_sf_lngamma_e(L + 1.0, ln1)
    else:
        p1 = gsl_sf_result_struct()
        gsl_sf_lngamma_complex_e(L + 1.0, eta, ln1, p1)
    gsl_sf_lngamma_e(2.0 * (L + 1.0), ln2)
    if L < -1.0:
        sgn = -sgn
    arg_val = L * 0.6931471805599453 - 0.5 * eta * 3.141592653589793 + ln1.val - ln2.val
    arg_err = ln1.err + ln2.err
    arg_err += 2.220446049250313e-16 * (abs(L * 0.6931471805599453) + abs(0.5 * eta * 3.141592653589793))
    return gsl_sf_exp_err_e(arg_val, arg_err, result)

def gsl_sf_coulomb_CL_e(lam, eta, result):
    if lam <= -1.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif abs(lam) < 2.220446049250313e-16:
        result.val = _sqrt(C0sq(eta))
        result.err = 4.440892098500626e-16 * result.val
        return 0
    else:
        return CLeta(lam, eta, result)

def gsl_sf_coulomb_CL_array(lam_min, kmax, eta, cl):
    cl_b, cl_o = cl or _N
    cl_0 = gsl_sf_result_struct()
    gsl_sf_coulomb_CL_e(lam_min, eta, cl_0)
    cl_b[cl_o] = cl_0.val
    for k in range(1, kmax + 1):
        L = lam_min + k
        cl_b[cl_o + k] = _fdiv(cl_b[cl_o + (k - 1)] * _hypot(L, eta), L * (2.0 * L + 1.0))
    return 0

def coulomb_connection(lam, eta, cos_phi, sin_phi):
    if eta > 1111.7464921451406:
        cos_phi[0][cos_phi[1]] = 1.0
        sin_phi[0][sin_phi[1]] = 0.0
        gsl_error('error', 15)
        return 15
    elif eta > 2.8682628019844705:
        eps = 2.0 * _exp(-6.283185307179586 * eta)
        tpl = _tan(3.141592653589793 * lam)
        dth = _fdiv(eps * tpl, tpl * tpl + 1.0)
        cos_phi[0][cos_phi[1]] = -1.0 + 0.5 * dth * dth
        sin_phi[0][sin_phi[1]] = -dth
        return 0
    else:
        X = _fdiv(_tanh(3.141592653589793 * eta), _tan(3.141592653589793 * lam))
        phi = -_atan(X) - (lam + 0.5) * 3.141592653589793
        cos_phi[0][cos_phi[1]] = _cos(phi)
        sin_phi[0][sin_phi[1]] = _sin(phi)
        return 0

def coulomb_FG_series(lam, eta, x, F, G):
    max_iter = 800
    ClamA = gsl_sf_result_struct()
    ClamB = gsl_sf_result_struct()
    stat_A = CLeta(lam, eta, ClamA)
    stat_B = CLeta(-lam - 1.0, eta, ClamB)
    tlp1 = 2.0 * lam + 1.0
    pow_x = _pow(x, lam)
    cos_phi_lam = [0.0]
    sin_phi_lam = [0.0]
    uA_mm2 = 1.0
    uA_mm1 = _fdiv(x * eta, lam + 1.0)
    uB_mm2 = 1.0
    uB_mm1 = -x * eta / lam if lam else _fdiv(-x * eta, lam)
    A_sum = uA_mm2 + uA_mm1
    B_sum = uB_mm2 + uB_mm1
    A_abs_del_prev = abs(A_sum)
    B_abs_del_prev = abs(B_sum)
    FA = gsl_sf_result_struct()
    FB = gsl_sf_result_struct()
    m = 2
    stat_conn = coulomb_connection(lam, eta, (cos_phi_lam, 0), (sin_phi_lam, 0))
    if stat_conn == 15:
        F.val = 0.0
        F.err = 0.0
        G.val = _inf
        G.err = _inf
        gsl_error('overflow', 16)
        return 16
    while m < max_iter:
        uA_m = _fdiv(x * (2.0 * eta * uA_mm1 - x * uA_mm2), m * (m + tlp1))
        uB_m = _fdiv(x * (2.0 * eta * uB_mm1 - x * uB_mm2), m * (m - tlp1))
        A_sum += uA_m
        B_sum += uB_m
        abs_dA = abs(uA_m)
        abs_dB = abs(uB_m)
        if m > 15:
            max_abs_dA = abs_dA if abs_dA > A_abs_del_prev else A_abs_del_prev
            max_abs_dB = abs_dB if abs_dB > B_abs_del_prev else B_abs_del_prev
            abs_A = abs(A_sum)
            abs_B = abs(B_sum)
            if _fdiv(max_abs_dA, max_abs_dA + abs_A) < 8.881784197001252e-16 and _fdiv(max_abs_dB, max_abs_dB + abs_B) < 8.881784197001252e-16:
                break
        A_abs_del_prev = abs_dA
        B_abs_del_prev = abs_dB
        uA_mm2 = uA_mm1
        uA_mm1 = uA_m
        uB_mm2 = uB_mm1
        uB_mm1 = uB_m
        m += 1
    FA.val = A_sum * ClamA.val * pow_x * x
    FA.err = abs(A_sum) * ClamA.err * pow_x * x + 4.440892098500626e-16 * abs(FA.val)
    FB.val = B_sum * ClamB.val / pow_x if pow_x else _fdiv(B_sum * ClamB.val, pow_x)
    FB.err = (abs(B_sum) * ClamB.err / pow_x if pow_x else _fdiv(abs(B_sum) * ClamB.err, pow_x)) + 4.440892098500626e-16 * abs(FB.val)
    F.val = FA.val
    F.err = FA.err
    G.val = (FA.val * cos_phi_lam[0] - FB.val) / sin_phi_lam[0] if sin_phi_lam[0] else _fdiv(FA.val * cos_phi_lam[0] - FB.val, sin_phi_lam[0])
    G.err = _fdiv(FA.err * abs(cos_phi_lam[0]) + FB.err, abs(sin_phi_lam[0]))
    if m >= max_iter:
        gsl_error('error', 11)
        return 11
    else:
        return stat_A if stat_A != 0 else stat_B if stat_B != 0 else 0

def coulomb_FG0_series(eta, x, F, G):
    max_iter = 800
    x2 = x * x
    tex = 2.0 * eta * x
    C0 = gsl_sf_result_struct()
    stat_CL = CLeta(0.0, eta, C0)
    r1pie = gsl_sf_result_struct()
    psi_stat = gsl_sf_psi_1piy_e(eta, r1pie)
    u_mm2 = 0.0
    u_mm1 = x
    v_mm2 = 1.0
    v_mm1 = tex * (0.15443132980306573 + r1pie.val)
    u_sum = u_mm2 + u_mm1
    v_sum = v_mm2 + v_mm1
    u_abs_del_prev = abs(u_sum)
    v_abs_del_prev = abs(v_sum)
    m = 2
    u_sum_err = 4.440892098500626e-16 * abs(u_sum)
    v_sum_err = 4.440892098500626e-16 * abs(v_sum)
    ln2x = _log(2.0 * x)
    while m < max_iter:
        m_mm1 = m * (m - 1.0)
        u_m = (tex * u_mm1 - x2 * u_mm2) / m_mm1 if m_mm1 else _fdiv(tex * u_mm1 - x2 * u_mm2, m_mm1)
        v_m = (tex * v_mm1 - x2 * v_mm2 - 2.0 * eta * (2 * m - 1) * u_m) / m_mm1 if m_mm1 else _fdiv(tex * v_mm1 - x2 * v_mm2 - 2.0 * eta * (2 * m - 1) * u_m, m_mm1)
        u_sum += u_m
        v_sum += v_m
        abs_du = abs(u_m)
        abs_dv = abs(v_m)
        u_sum_err += 4.440892098500626e-16 * abs_du
        v_sum_err += 4.440892098500626e-16 * abs_dv
        if m > 15:
            max_abs_du = abs_du if abs_du > u_abs_del_prev else u_abs_del_prev
            max_abs_dv = abs_dv if abs_dv > v_abs_del_prev else v_abs_del_prev
            abs_u = abs(u_sum)
            abs_v = abs(v_sum)
            if _fdiv(max_abs_du, max_abs_du + abs_u) < 8.881784197001252e-15 and _fdiv(max_abs_dv, max_abs_dv + abs_v) < 8.881784197001252e-15:
                break
        u_abs_del_prev = abs_du
        v_abs_del_prev = abs_dv
        u_mm2 = u_mm1
        u_mm1 = u_m
        v_mm2 = v_mm1
        v_mm1 = v_m
        m += 1
    F.val = C0.val * u_sum
    F.err = C0.err * abs(u_sum)
    F.err += abs(C0.val) * u_sum_err
    F.err += 4.440892098500626e-16 * abs(F.val)
    G.val = (v_sum + 2.0 * eta * u_sum * ln2x) / C0.val if C0.val else _fdiv(v_sum + 2.0 * eta * u_sum * ln2x, C0.val)
    G.err = _fdiv(abs(v_sum) + abs(2.0 * eta * u_sum * ln2x), abs(C0.val)) * abs(C0.err / C0.val if C0.val else _fdiv(C0.err, C0.val))
    G.err += _fdiv(v_sum_err + abs(2.0 * eta * u_sum_err * ln2x), abs(C0.val))
    G.err += 4.440892098500626e-16 * abs(G.val)
    if m == max_iter:
        gsl_error('error', 11)
        return 11
    else:
        return psi_stat if psi_stat != 0 else stat_CL if stat_CL != 0 else 0

def coulomb_FGmhalf_series(eta, x, F, G):
    max_iter = 800
    rx = _sqrt(x)
    x2 = x * x
    tex = 2.0 * eta * x
    Cmhalf = gsl_sf_result_struct()
    stat_CL = CLeta(-0.5, eta, Cmhalf)
    u_mm2 = 1.0
    u_mm1 = tex * u_mm2
    rpsi_1pe = gsl_sf_result_struct()
    rpsi_1p2e = gsl_sf_result_struct()
    m = 2
    gsl_sf_psi_1piy_e(eta, rpsi_1pe)
    gsl_sf_psi_1piy_e(2.0 * eta, rpsi_1p2e)
    v_mm2 = 0.46128414924312044 - rpsi_1pe.val + 2.0 * rpsi_1p2e.val
    v_mm1 = tex * (v_mm2 - 2.0 * u_mm2)
    f_sum = u_mm2 + u_mm1
    g_sum = v_mm2 + v_mm1
    while m < max_iter:
        m2 = float(m * m)
        u_m = (tex * u_mm1 - x2 * u_mm2) / m2 if m2 else _fdiv(tex * u_mm1 - x2 * u_mm2, m2)
        v_m = (tex * v_mm1 - x2 * v_mm2 - 2.0 * m * u_m) / m2 if m2 else _fdiv(tex * v_mm1 - x2 * v_mm2 - 2.0 * m * u_m, m2)
        f_sum += u_m
        g_sum += v_m
        if (f_sum != 0.0 and g_sum != 0.0) and abs(u_m / f_sum if f_sum else _fdiv(u_m, f_sum)) + abs(v_m / g_sum if g_sum else _fdiv(v_m, g_sum)) < 2.220446049250313e-15:
            break
        u_mm2 = u_mm1
        u_mm1 = u_m
        v_mm2 = v_mm1
        v_mm1 = v_m
        m += 1
    F.val = Cmhalf.val * rx * f_sum
    F.err = Cmhalf.err * abs(rx * f_sum) + 4.440892098500626e-16 * abs(F.val)
    tmp1 = f_sum * _log(x)
    G.val = -rx * (tmp1 + g_sum) / Cmhalf.val if Cmhalf.val else _fdiv(-rx * (tmp1 + g_sum), Cmhalf.val)
    G.err = _fdiv(abs(rx) * (abs(tmp1) + abs(g_sum)), abs(Cmhalf.val)) * abs(Cmhalf.err / Cmhalf.val if Cmhalf.val else _fdiv(Cmhalf.err, Cmhalf.val))
    if m == max_iter:
        gsl_error('error', 11)
        return 11
    else:
        return stat_CL

def coulomb_F_recur(lam_min, kmax, eta, x, F_lam_max, Fp_lam_max, F_lam_min, Fp_lam_min):
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    fcl = F_lam_max
    fpl = Fp_lam_max
    lam_max = lam_min + kmax
    lam = lam_max
    for k in range(kmax - 1, 0 - 1, -1):
        el = eta / lam if lam else _fdiv(eta, lam)
        rl = _hypot(1.0, el)
        sl = el + lam * x_inv
        fc_lm1 = (fcl * sl + fpl) / rl if rl else _fdiv(fcl * sl + fpl, rl)
        fpl = fc_lm1 * sl - fcl * rl
        fcl = fc_lm1
        lam -= 1.0
    F_lam_min[0][F_lam_min[1]] = fcl
    Fp_lam_min[0][Fp_lam_min[1]] = fpl
    return 0

def coulomb_G_recur(lam_min, kmax, eta, x, G_lam_min, Gp_lam_min, G_lam_max, Gp_lam_max):
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    gcl = G_lam_min
    gpl = Gp_lam_min
    lam = lam_min + 1.0
    for k in range(1, kmax + 1):
        el = eta / lam if lam else _fdiv(eta, lam)
        rl = _hypot(1.0, el)
        sl = el + lam * x_inv
        gcl1 = (sl * gcl - gpl) / rl if rl else _fdiv(sl * gcl - gpl, rl)
        gpl = rl * gcl - sl * gcl1
        gcl = gcl1
        lam += 1.0
    G_lam_max[0][G_lam_max[1]] = gcl
    Gp_lam_max[0][Gp_lam_max[1]] = gpl
    return 0

def coulomb_CF1(lambda_, eta, x, fcl_sign, result, count):
    CF1_small = 1e-30
    CF1_abort = 100000.0
    CF1_acc = 4.440892098500626e-16
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    px = lambda_ + 1.0 + CF1_abort
    pk = lambda_ + 1.0
    F = (eta / pk if pk else _fdiv(eta, pk)) + pk * x_inv
    fcl_sign[0][fcl_sign[1]] = 1.0
    count[0][count[1]] = 0
    if abs(F) < CF1_small:
        F = CF1_small
    D = 0.0
    C = F
    while True:
        pk1 = pk + 1.0
        ek = eta / pk if pk else _fdiv(eta, pk)
        rk2 = 1.0 + ek * ek
        tk = (pk + pk1) * (x_inv + (ek / pk1 if pk1 else _fdiv(ek, pk1)))
        D = tk - rk2 * D
        C = tk - (rk2 / C if C else _fdiv(rk2, C))
        if abs(C) < CF1_small:
            C = CF1_small
        if abs(D) < CF1_small:
            D = CF1_small
        D = 1.0 / D if D else _fdiv(1.0, D)
        df = D * C
        F = F * df
        if D < 0.0:
            fcl_sign[0][fcl_sign[1]] = -fcl_sign[0][fcl_sign[1]]
        pk = pk1
        if pk > px:
            result[0][result[1]] = F
            gsl_error('error', 10)
            return 10
        count[0][count[1]] += 1
        if not abs(df - 1.0) > CF1_acc:
            break
    result[0][result[1]] = F
    return 0

def coulomb_CF2(lambda_, eta, x, result_P, result_Q, count):
    status = 0
    CF2_acc = 8.881784197001252e-16
    CF2_abort = 200000.0
    wi = 2.0 * eta
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    e2mm1 = eta * eta + lambda_ * (lambda_ + 1.0)
    ar = -e2mm1
    ai = eta
    br = 2.0 * (x - eta)
    bi = 2.0
    dr = _fdiv(br, br * br + bi * bi)
    di = _fdiv(-bi, br * br + bi * bi)
    dp = -x_inv * (ar * di + ai * dr)
    dq = x_inv * (ar * dr - ai * di)
    pk = 0.0
    P = 0.0
    Q = 1.0 - eta * x_inv
    count[0][count[1]] = 0
    while True:
        P += dp
        Q += dq
        pk += 2.0
        ar += pk
        ai += wi
        bi += 2.0
        D = ar * dr - ai * di + br
        di = ai * dr + ar * di + bi
        C = _fdiv(1.0, D * D + di * di)
        dr = C * D
        di = -C * di
        A = br * dr - bi * di - 1.0
        B = bi * dr + br * di
        C = dp * A - dq * B
        dq = dp * B + dq * A
        dp = C
        if pk > CF2_abort:
            status = 10
            break
        count[0][count[1]] += 1
        if not abs(dp) + abs(dq) > (abs(P) + abs(Q)) * CF2_acc:
            break
    if Q < CF2_abort * 2.220446049250313e-16 * abs(P):
        status = 17
    result_P[0][result_P[1]] = P
    result_Q[0][result_Q[1]] = Q
    return status

def coulomb_jwkb(lam, eta, x, fjwkb, gjwkb, exponent):
    llp1 = lam * (lam + 1.0) + 0.17142857142857143
    llp1_eff = llp1 if llp1 > 0.0 else 0.0
    rho_ghalf = _sqrt(x * (2.0 * eta - x) + llp1_eff)
    sinh_arg = _sqrt(_fdiv(llp1_eff, eta * eta + llp1_eff)) * rho_ghalf / x if x else _fdiv(_sqrt(_fdiv(llp1_eff, eta * eta + llp1_eff)) * rho_ghalf, x)
    sinh_inv = _log(sinh_arg + _hypot(1.0, sinh_arg))
    phi = abs(rho_ghalf - eta * _atan2(rho_ghalf, x - eta) - _sqrt(llp1_eff) * sinh_inv)
    zeta_half = _pow(3.0 * phi / 2.0, 0.3333333333333333)
    prefactor = _sqrt(_fdiv(3.141592653589793 * phi * x, 6.0 * rho_ghalf))
    F = prefactor * 3.0 / zeta_half if zeta_half else _fdiv(prefactor * 3.0, zeta_half)
    G = prefactor * 3.0 / zeta_half if zeta_half else _fdiv(prefactor * 3.0, zeta_half)
    airy_scale_exp = phi
    ai = gsl_sf_result_struct()
    bi = gsl_sf_result_struct()
    gsl_sf_airy_Ai_scaled_e(zeta_half * zeta_half, 0, ai)
    gsl_sf_airy_Bi_scaled_e(zeta_half * zeta_half, 0, bi)
    F *= ai.val
    G *= bi.val
    F_exp = _log(F) - airy_scale_exp
    G_exp = _log(G) + airy_scale_exp
    if G_exp >= 709.782712893384:
        fjwkb.val = F
        gjwkb.val = G
        fjwkb.err = 0.001 * abs(F)
        gjwkb.err = 0.001 * abs(G)
        exponent[0][exponent[1]] = airy_scale_exp
        gsl_error('error', 16)
        return 16
    else:
        fjwkb.val = _exp(F_exp)
        gjwkb.val = _exp(G_exp)
        fjwkb.err = 0.001 * abs(fjwkb.val)
        gjwkb.err = 0.001 * abs(gjwkb.val)
        exponent[0][exponent[1]] = 0.0
        return 0

def gsl_sf_coulomb_wave_FG_e(eta, x, lam_F, k_lam_G, F, Fp, G, Gp, exp_F, exp_G):
    lam_G = lam_F - k_lam_G
    if (x < 0.0 or lam_F <= -0.5) or lam_G <= -0.5:
        F.val = 0.0
        F.err = 0.0
        Fp.val = 0.0
        Fp.err = 0.0
        G.val = 0.0
        G.err = 0.0
        Gp.val = 0.0
        Gp.err = 0.0
        exp_F[0][exp_F[1]] = 0.0
        exp_G[0][exp_G[1]] = 0.0
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        C0 = gsl_sf_result_struct()
        CLeta(0.0, eta, C0)
        F.val = 0.0
        F.err = 0.0
        Fp.val = 0.0
        Fp.err = 0.0
        G.val = 0.0
        G.err = 0.0
        Gp.val = 0.0
        Gp.err = 0.0
        exp_F[0][exp_F[1]] = 0.0
        exp_G[0][exp_G[1]] = 0.0
        if lam_F == 0.0:
            Fp.val = C0.val
            Fp.err = C0.err
        if lam_G == 0.0:
            Gp.val = 1.0 / C0.val if C0.val else _fdiv(1.0, C0.val)
            Gp.err = _fdiv(abs(C0.err / C0.val if C0.val else _fdiv(C0.err, C0.val)), abs(C0.val))
        gsl_error('domain error', 1)
        return 1
    elif (x < 1.2 and 6.283185307179586 * eta < 637.5567766790377) and abs(eta * x) < 10.0:
        SMALL = 1.4901161193847656e-08
        N = _int(lam_F + 0.5)
        span = k_lam_G if k_lam_G > N else N
        lam_min = lam_F - N
        F_lam_F = [0.0]
        G_lam_G = [0.0]
        Gp_lam_G = [0.0]
        Fp_over_F_lam_F = [0.0]
        F_sign_lam_F = [0.0]
        F_lam_min_unnorm = [0.0]
        Fp_lam_min_unnorm = [0.0]
        F_lam_min = gsl_sf_result_struct()
        G_lam_min = gsl_sf_result_struct()
        Gp_lam_min = gsl_sf_result_struct()
        CF1_count = [0]
        stat_CF1 = coulomb_CF1(lam_F, eta, x, (F_sign_lam_F, 0), (Fp_over_F_lam_F, 0), (CF1_count, 0))
        F_lam_F[0] = SMALL
        Fp_lam_F = Fp_over_F_lam_F[0] * F_lam_F[0]
        if span != 0:
            stat_Fr = coulomb_F_recur(lam_min, span, eta, x, F_lam_F[0], Fp_lam_F, (F_lam_min_unnorm, 0), (Fp_lam_min_unnorm, 0))
        else:
            F_lam_min_unnorm[0] = F_lam_F[0]
            Fp_lam_min_unnorm[0] = Fp_lam_F
            stat_Fr = 0
        if lam_min == -0.5:
            stat_ser = coulomb_FGmhalf_series(eta, x, F_lam_min, G_lam_min)
        elif lam_min == 0.0:
            stat_ser = coulomb_FG0_series(eta, x, F_lam_min, G_lam_min)
        elif lam_min == 0.5:
            F.val = F_lam_F[0]
            F.err = 4.440892098500626e-16 * abs(F.val)
            Fp.val = Fp_lam_F
            Fp.err = 4.440892098500626e-16 * abs(Fp.val)
            G.val = G_lam_G[0]
            G.err = 4.440892098500626e-16 * abs(G.val)
            Gp.val = Gp_lam_G[0]
            Gp.err = 4.440892098500626e-16 * abs(Gp.val)
            exp_F[0][exp_F[1]] = 0.0
            exp_G[0][exp_G[1]] = 0.0
            gsl_error('error', 7)
            return 7
        else:
            stat_ser = coulomb_FG_series(lam_min, eta, x, F_lam_min, G_lam_min)
        Fp_over_F_lam_min = Fp_lam_min_unnorm[0] / F_lam_min_unnorm[0] if F_lam_min_unnorm[0] else _fdiv(Fp_lam_min_unnorm[0], F_lam_min_unnorm[0])
        Gp_lam_min.val = Fp_over_F_lam_min * G_lam_min.val - (1.0 / F_lam_min.val if F_lam_min.val else _fdiv(1.0, F_lam_min.val))
        Gp_lam_min.err = abs(Fp_over_F_lam_min) * G_lam_min.err
        Gp_lam_min.err += abs(1.0 / F_lam_min.val if F_lam_min.val else _fdiv(1.0, F_lam_min.val)) * abs(F_lam_min.err / F_lam_min.val if F_lam_min.val else _fdiv(F_lam_min.err, F_lam_min.val))
        F_scale = F_lam_min.val / F_lam_min_unnorm[0] if F_lam_min_unnorm[0] else _fdiv(F_lam_min.val, F_lam_min_unnorm[0])
        F_scale_frac_err = abs(F_lam_min.err / F_lam_min.val if F_lam_min.val else _fdiv(F_lam_min.err, F_lam_min.val))
        F_unnorm_frac_err = 4.440892098500626e-16 * (CF1_count[0] + span + 1)
        F_lam_F[0] *= F_scale
        F_lam_F_err = abs(F_lam_F[0]) * (F_unnorm_frac_err + F_scale_frac_err)
        Fp_lam_F *= F_scale
        Fp_lam_F_err = abs(Fp_lam_F) * (F_unnorm_frac_err + F_scale_frac_err)
        stat_Gr = coulomb_G_recur(lam_min, N - k_lam_G if N - k_lam_G > 0 else 0, eta, x, G_lam_min.val, Gp_lam_min.val, (G_lam_G, 0), (Gp_lam_G, 0))
        F.val = F_lam_F[0]
        F.err = F_lam_F_err
        F.err += 4.440892098500626e-16 * abs(F_lam_F[0])
        Fp.val = Fp_lam_F
        Fp.err = Fp_lam_F_err
        Fp.err += 4.440892098500626e-16 * abs(Fp_lam_F)
        Gerr_frac = abs(G_lam_min.err / G_lam_min.val if G_lam_min.val else _fdiv(G_lam_min.err, G_lam_min.val)) + abs(Gp_lam_min.err / Gp_lam_min.val if Gp_lam_min.val else _fdiv(Gp_lam_min.err, Gp_lam_min.val))
        G.val = G_lam_G[0]
        G.err = Gerr_frac * abs(G_lam_G[0])
        G.err += 2.0 * (CF1_count[0] + 1) * 2.220446049250313e-16 * abs(G.val)
        Gp.val = Gp_lam_G[0]
        Gp.err = Gerr_frac * abs(Gp.val)
        Gp.err += 2.0 * (CF1_count[0] + 1) * 2.220446049250313e-16 * abs(Gp.val)
        exp_F[0][exp_F[1]] = 0.0
        exp_G[0][exp_G[1]] = 0.0
        return stat_ser if stat_ser != 0 else stat_CF1 if stat_CF1 != 0 else stat_Fr if stat_Fr != 0 else stat_Gr if stat_Gr != 0 else 0
    elif x < 2.0 * eta:
        F_lam_F_1 = gsl_sf_result_struct()
        G_lam_F = gsl_sf_result_struct()
        F_lam_G = gsl_sf_result_struct()
        G_lam_G_1 = gsl_sf_result_struct()
        exp_lam_F = [0.0]
        exp_lam_G = [0.0]
        CF1_count = [0]
        Fp_over_F_lam_F = [0.0]
        Fp_over_F_lam_G = [0.0]
        F_sign_lam_F = [0.0]
        F_sign_lam_G = [0.0]
        stat_lam_F = coulomb_jwkb(lam_F, eta, x, F_lam_F_1, G_lam_F, (exp_lam_F, 0))
        if k_lam_G == 0:
            stat_lam_G = stat_lam_F
            F_lam_G = F_lam_F_1.copy()
            G_lam_G_1 = G_lam_F.copy()
            exp_lam_G[0] = exp_lam_F[0]
        else:
            stat_lam_G = coulomb_jwkb(lam_G, eta, x, F_lam_G, G_lam_G_1, (exp_lam_G, 0))
        stat_CF1_lam_F = coulomb_CF1(lam_F, eta, x, (F_sign_lam_F, 0), (Fp_over_F_lam_F, 0), (CF1_count, 0))
        if k_lam_G == 0:
            stat_CF1_lam_G = stat_CF1_lam_F
            F_sign_lam_G[0] = F_sign_lam_F[0]
            Fp_over_F_lam_G[0] = Fp_over_F_lam_F[0]
        else:
            stat_CF1_lam_G = coulomb_CF1(lam_G, eta, x, (F_sign_lam_G, 0), (Fp_over_F_lam_G, 0), (CF1_count, 0))
        F.val = F_lam_F_1.val
        F.err = F_lam_F_1.err
        G.val = G_lam_G_1.val
        G.err = G_lam_G_1.err
        Fp.val = Fp_over_F_lam_F[0] * F_lam_F_1.val
        Fp.err = abs(Fp_over_F_lam_F[0]) * F_lam_F_1.err
        Fp.err += 4.440892098500626e-16 * abs(Fp.val)
        Gp.val = Fp_over_F_lam_G[0] * G_lam_G_1.val - (1.0 / F_lam_G.val if F_lam_G.val else _fdiv(1.0, F_lam_G.val))
        Gp.err = abs(Fp_over_F_lam_G[0]) * G_lam_G_1.err
        Gp.err += abs(1.0 / F_lam_G.val if F_lam_G.val else _fdiv(1.0, F_lam_G.val)) * abs(F_lam_G.err / F_lam_G.val if F_lam_G.val else _fdiv(F_lam_G.err, F_lam_G.val))
        exp_F[0][exp_F[1]] = exp_lam_F[0]
        exp_G[0][exp_G[1]] = exp_lam_G[0]
        if stat_lam_F == 16 or stat_lam_G == 16:
            gsl_error('overflow', 16)
            return 16
        else:
            return stat_lam_F if stat_lam_F != 0 else stat_lam_G if stat_lam_G != 0 else 0
    else:
        SMALL = 1.4901161193847656e-08
        C = 0.5 * _sqrt(1.0 + 4.0 * x * (x - 2.0 * eta))
        N = _int(_ceil(lam_F - C + 0.5))
        lam_0 = lam_F - (N if N > 0 else 0)
        lam_min = lam_0 if lam_0 < lam_G else lam_G
        F_lam_F = [0.0]
        G_lam_G = [0.0]
        Gp_lam_G = [0.0]
        F_lam_min_unnorm = [0.0]
        Fp_lam_min_unnorm = [0.0]
        F_lam_min_1 = [0.0]
        G_lam_min_1 = [0.0]
        Fp_over_F_lam_F = [0.0]
        F_sign_lam_F = [0.0]
        P_lam_min = [0.0]
        Q_lam_min = [0.0]
        CF1_count = [0]
        CF2_count = [0]
        stat_CF1 = coulomb_CF1(lam_F, eta, x, (F_sign_lam_F, 0), (Fp_over_F_lam_F, 0), (CF1_count, 0))
        F_lam_F[0] = F_sign_lam_F[0] * SMALL
        Fp_lam_F = Fp_over_F_lam_F[0] * F_lam_F[0]
        F_recur_count = k_lam_G if k_lam_G > N else N
        stat_Fr = coulomb_F_recur(lam_min, F_recur_count, eta, x, F_lam_F[0], Fp_lam_F, (F_lam_min_unnorm, 0), (Fp_lam_min_unnorm, 0))
        Fp_over_F_lam_min = Fp_lam_min_unnorm[0] / F_lam_min_unnorm[0] if F_lam_min_unnorm[0] else _fdiv(Fp_lam_min_unnorm[0], F_lam_min_unnorm[0])
        stat_CF2 = coulomb_CF2(lam_min, eta, x, (P_lam_min, 0), (Q_lam_min, 0), (CF2_count, 0))
        alpha = Fp_over_F_lam_min - P_lam_min[0]
        gamma = alpha / Q_lam_min[0] if Q_lam_min[0] else _fdiv(alpha, Q_lam_min[0])
        F_sign_lam_min = float(1 if F_lam_min_unnorm[0] >= 0.0 else -1)
        F_lam_min_1[0] = _fdiv(F_sign_lam_min, _sqrt((alpha * alpha / Q_lam_min[0] if Q_lam_min[0] else _fdiv(alpha * alpha, Q_lam_min[0])) + Q_lam_min[0]))
        Fp_lam_min = Fp_over_F_lam_min * F_lam_min_1[0]
        G_lam_min_1[0] = gamma * F_lam_min_1[0]
        Gp_lam_min_1 = (P_lam_min[0] * gamma - Q_lam_min[0]) * F_lam_min_1[0]
        F_scale = F_lam_min_1[0] / F_lam_min_unnorm[0] if F_lam_min_unnorm[0] else _fdiv(F_lam_min_1[0], F_lam_min_unnorm[0])
        F_lam_F[0] *= F_scale
        Fp_lam_F *= F_scale
        G_recur_count = N - k_lam_G if N - k_lam_G > 0 else 0
        stat_Gr = coulomb_G_recur(lam_min, G_recur_count, eta, x, G_lam_min_1[0], Gp_lam_min_1, (G_lam_G, 0), (Gp_lam_G, 0))
        err_amplify = float(CF1_count[0] + CF2_count[0] + F_recur_count + G_recur_count + 1)
        F.val = F_lam_F[0]
        F.err = 8.0 * err_amplify * 2.220446049250313e-16 * abs(F.val)
        Fp.val = Fp_lam_F
        Fp.err = 8.0 * err_amplify * 2.220446049250313e-16 * abs(Fp.val)
        G.val = G_lam_G[0]
        G.err = 8.0 * err_amplify * 2.220446049250313e-16 * abs(G.val)
        Gp.val = Gp_lam_G[0]
        Gp.err = 8.0 * err_amplify * 2.220446049250313e-16 * abs(Gp.val)
        exp_F[0][exp_F[1]] = 0.0
        exp_G[0][exp_G[1]] = 0.0
        return stat_CF1 if stat_CF1 != 0 else stat_CF2 if stat_CF2 != 0 else stat_Fr if stat_Fr != 0 else stat_Gr if stat_Gr != 0 else 0

def gsl_sf_coulomb_wave_F_array(lam_min, kmax, eta, x, fc_array, F_exp):
    fc_array_b, fc_array_o = fc_array or _N
    if x == 0.0:
        F_exp[0][F_exp[1]] = 0.0
        for k in range(kmax + 1):
            fc_array_b[fc_array_o + k] = 0.0
        if lam_min == 0.0:
            f_0 = gsl_sf_result_struct()
            CLeta(0.0, eta, f_0)
            fc_array_b[fc_array_o] = f_0.val
        return 0
    else:
        x_inv = 1.0 / x if x else _fdiv(1.0, x)
        lam_max = lam_min + kmax
        F = gsl_sf_result_struct()
        Fp = gsl_sf_result_struct()
        G = gsl_sf_result_struct()
        Gp = gsl_sf_result_struct()
        G_exp = [0.0]
        stat_FG = gsl_sf_coulomb_wave_FG_e(eta, x, lam_max, 0, F, Fp, G, Gp, F_exp, (G_exp, 0))
        fcl = F.val
        fpl = Fp.val
        lam = lam_max
        fc_array_b[fc_array_o + kmax] = F.val
        for k in range(kmax - 1, 0 - 1, -1):
            el = eta / lam if lam else _fdiv(eta, lam)
            rl = _hypot(1.0, el)
            sl = el + lam * x_inv
            fc_lm1 = (fcl * sl + fpl) / rl if rl else _fdiv(fcl * sl + fpl, rl)
            fc_array_b[fc_array_o + k] = fc_lm1
            fpl = fc_lm1 * sl - fcl * rl
            fcl = fc_lm1
            lam -= 1.0
        return stat_FG

def gsl_sf_coulomb_wave_FG_array(lam_min, kmax, eta, x, fc_array, gc_array, F_exp, G_exp):
    fc_array_b, fc_array_o = fc_array or _N
    gc_array_b, gc_array_o = gc_array or _N
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    lam_max = lam_min + kmax
    F = gsl_sf_result_struct()
    Fp = gsl_sf_result_struct()
    G = gsl_sf_result_struct()
    Gp = gsl_sf_result_struct()
    stat_FG = gsl_sf_coulomb_wave_FG_e(eta, x, lam_max, kmax, F, Fp, G, Gp, F_exp, G_exp)
    fcl = F.val
    fpl = Fp.val
    lam = lam_max
    fc_array_b[fc_array_o + kmax] = F.val
    for k in range(kmax - 1, 0 - 1, -1):
        el = eta / lam if lam else _fdiv(eta, lam)
        rl = _hypot(1.0, el)
        sl = el + lam * x_inv
        fc_lm1 = (fcl * sl + fpl) / rl if rl else _fdiv(fcl * sl + fpl, rl)
        fc_array_b[fc_array_o + k] = fc_lm1
        fpl = fc_lm1 * sl - fcl * rl
        fcl = fc_lm1
        lam -= 1.0
    gcl = G.val
    gpl = Gp.val
    lam = lam_min + 1.0
    gc_array_b[gc_array_o] = G.val
    for k in range(1, kmax + 1):
        el = eta / lam if lam else _fdiv(eta, lam)
        rl = _hypot(1.0, el)
        sl = el + lam * x_inv
        gcl1 = (sl * gcl - gpl) / rl if rl else _fdiv(sl * gcl - gpl, rl)
        gc_array_b[gc_array_o + k] = gcl1
        gpl = rl * gcl - sl * gcl1
        gcl = gcl1
        lam += 1.0
    return stat_FG

def gsl_sf_coulomb_wave_FGp_array(lam_min, kmax, eta, x, fc_array, fcp_array, gc_array, gcp_array, F_exp, G_exp):
    fc_array_b, fc_array_o = fc_array or _N
    fcp_array_b, fcp_array_o = fcp_array or _N
    gc_array_b, gc_array_o = gc_array or _N
    gcp_array_b, gcp_array_o = gcp_array or _N
    x_inv = 1.0 / x if x else _fdiv(1.0, x)
    lam_max = lam_min + kmax
    F = gsl_sf_result_struct()
    Fp = gsl_sf_result_struct()
    G = gsl_sf_result_struct()
    Gp = gsl_sf_result_struct()
    stat_FG = gsl_sf_coulomb_wave_FG_e(eta, x, lam_max, kmax, F, Fp, G, Gp, F_exp, G_exp)
    fcl = F.val
    fpl = Fp.val
    lam = lam_max
    fc_array_b[fc_array_o + kmax] = F.val
    fcp_array_b[fcp_array_o + kmax] = Fp.val
    for k in range(kmax - 1, 0 - 1, -1):
        el = eta / lam if lam else _fdiv(eta, lam)
        rl = _hypot(1.0, el)
        sl = el + lam * x_inv
        fc_lm1 = (fcl * sl + fpl) / rl if rl else _fdiv(fcl * sl + fpl, rl)
        fc_array_b[fc_array_o + k] = fc_lm1
        fpl = fc_lm1 * sl - fcl * rl
        fcp_array_b[fcp_array_o + k] = fpl
        fcl = fc_lm1
        lam -= 1.0
    gcl = G.val
    gpl = Gp.val
    lam = lam_min + 1.0
    gc_array_b[gc_array_o] = G.val
    gcp_array_b[gcp_array_o] = Gp.val
    for k in range(1, kmax + 1):
        el = eta / lam if lam else _fdiv(eta, lam)
        rl = _hypot(1.0, el)
        sl = el + lam * x_inv
        gcl1 = (sl * gcl - gpl) / rl if rl else _fdiv(sl * gcl - gpl, rl)
        gc_array_b[gc_array_o + k] = gcl1
        gpl = rl * gcl - sl * gcl1
        gcp_array_b[gcp_array_o + k] = gpl
        gcl = gcl1
        lam += 1.0
    return stat_FG

def gsl_sf_coulomb_wave_sphF_array(lam_min, kmax, eta, x, fc_array, F_exp):
    fc_array_b, fc_array_o = fc_array or _N
    if x < 0.0 or lam_min < -0.5:
        gsl_error('domain error', 1)
        return 1
    elif x < 5.562684646268004e-308:
        for k in range(kmax + 1):
            fc_array_b[fc_array_o + k] = 0.0
        if lam_min == 0.0:
            fc_array_b[fc_array_o] = _sqrt(C0sq(eta))
        F_exp[0][F_exp[1]] = 0.0
        if x == 0.0:
            return 0
        else:
            gsl_error('underflow', 15)
            return 15
    else:
        stat_F = gsl_sf_coulomb_wave_F_array(lam_min, kmax, eta, x, fc_array, F_exp)
        for k in range(kmax + 1):
            fc_array_b[fc_array_o + k] = fc_array_b[fc_array_o + k] / x if x else _fdiv(fc_array_b[fc_array_o + k], x)
        return stat_F
from .._err import gsl_error
from ..specfunc.airy import gsl_sf_airy_Ai_scaled_e, gsl_sf_airy_Bi_scaled_e
from ..specfunc.exp import gsl_sf_exp_err_e
from ..specfunc.exp_.expm1 import gsl_sf_expm1_e
from ..specfunc.gamma import gsl_sf_lngamma_complex_e
from ..specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ..specfunc.gamma_.psi import gsl_sf_psi_1piy_e
