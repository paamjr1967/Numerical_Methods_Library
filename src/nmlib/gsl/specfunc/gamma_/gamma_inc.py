"""Translated from specfunc/gamma/gamma_inc.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _exp, _fdiv, _floor, _idiv, _inf, _int, _log, _nan, _pow, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct
_gamma_stirling_delta_c = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057, -1.3924322169059011, 13.402864044168393]
_gamma_inc_rgamma1pm1_c = [0.5772156649015329, -0.6558780715202539, -0.04200263503409524, 0.16653861138229148, -0.04219773455554433, -0.009621971527876973, 0.0072189432466631, -0.0011651675918590652, -0.00021524167411495098, 0.0001280502823881162, -2.013485478078824e-05, -1.2504934821426706e-06, 1.133027231981696e-06, -2.056338416977607e-07, 6.116095104481416e-09, 5.002007644469223e-09, -1.18127457048702e-09, 1.0434267116911005e-10, 7.782263439905071e-12]
_gamma_inc_temme_eval_gamma_inc_temme_d = [1.0, -0.3333333333333333, 0.08333333333333333, -0.014814814814814815, 0.0011574074074074073, 0.0003527336860670194, -0.0001787551440329218, 3.919263178522438e-05, -2.185448510679992e-06, -1.85406221071516e-06, 8.296711340953087e-07, -1.7665952736826078e-07, 6.707853543401498e-09, 1.0261809784240309e-08, -4.382036018453353e-09, 9.14769958223679e-10, -2.5514193994946248e-11, -5.830772132550426e-11, 2.4361948020667415e-11, -5.0276692801141755e-12, 1.1004392031956135e-13, 3.371763262400985e-13, -1.392388722418162e-13, 2.8534893807047445e-14, -5.139111834242572e-16, -1.9752288294349442e-15]

def gamma_stirling_delta(x):
    z = _fdiv(1.0, x * x)
    p = _gamma_stirling_delta_c[10]
    for k in range(9, 0 - 1, -1):
        p = p * z + _gamma_stirling_delta_c[k]
    return p / x if x else _fdiv(p, x)

def gamma_div_rem(x, a, q):
    p = gsl_dd_two_prod(q, a)
    return x - p.hi - p.lo

def gamma_pow_exp_scaled(a, x, d, s, m_out, dm_out, k_out):
    q = x / a if a else _fdiv(x, a)
    base = q
    dm = 0.0
    eb = 0
    e = [0]
    p = gsl_dd()
    m_out[0][m_out[1]] = 0.0
    dm_out[0][dm_out[1]] = 0.0
    k_out[0][k_out[1]] = 0
    if not a < 1e+20 or not abs(d) <= 1000000.0:
        return 1 if (d < -1000000.0 and a < 1e+20) and a * _log(q) + d < -794.4400719213812 else 0
    m = _pow(base, a)
    if (not (m > 1e-300 and m < 1e+280) and a == _floor(a)) and a <= 1000000.0:
        base = gsl_frexp(q, (e, 0))
        if base < 0.7071067811865476:
            base *= 2.0
            e[0] -= 1
        eb = e[0] * _int(a)
        m = _pow(base, a)
    if not (m > 1e-300 and m < 1e+280):
        h = _pow(base, 0.5 * a)
        if h > 1e-280 and h < 1e+280:
            f = gsl_frexp(h, (e, 0))
            f2 = gsl_dd_two_prod(f, f)
            m = f2.hi
            dm = f2.lo / m if m else _fdiv(f2.lo, m)
            eb += 2 * e[0]
        else:
            return a * _log(q) + d + s < -794.4400719213812
    k = _floor(d / 0.6931471805599453 + 0.5)
    t = d - k * 0.6931471803691238 - k * 1.9082149292705877e-10 + ((gamma_div_rem(x, a, q) / q if q else _fdiv(gamma_div_rem(x, a, q), q)) + s)
    p = gsl_dd_two_prod(m, _exp(t))
    m_out[0][m_out[1]] = p.hi
    dm_out[0][dm_out[1]] = dm + (p.lo / p.hi if p.hi else _fdiv(p.lo, p.hi))
    k_out[0][k_out[1]] = _int(k + float(eb))
    return 1

def gsl_sf_gamma_inc_P_e(a, x, result):
    if (((a <= 0.0 or x < 0.0) or gsl_isnan(a)) or gsl_isnan(x)) or (a == _inf and x == _inf):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0 or a == _inf:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x == _inf:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif a < 1.0 and x < 1.1:
        return gamma_inc_P_taylor_x(a, x, result)
    elif gamma_inc_use_temme(a, x):
        return gamma_inc_temme_eval(a, x, 0, result)
    elif x <= a:
        return gamma_inc_P_series(a, x, result)
    else:
        q = gsl_sf_result_struct()
        status = gsl_sf_gamma_inc_Q_e(a, x, q)
        if status:
            return status
        if q.val > 0.5:
            return gamma_inc_P_series(a, x, result)
        return gamma_inc_complement(q, result)

def gsl_sf_gamma_inc_Q_e(a, x, result):
    if (((a < 0.0 or x < 0.0) or gsl_isnan(a)) or gsl_isnan(x)) or (a == _inf and x == _inf):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0 or a == _inf:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif a == 0.0 or x == _inf:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif a <= 2.0:
        return gamma_inc_Q_small_a(a, x, result)
    elif gamma_inc_use_temme(a, x):
        return gamma_inc_temme_eval(a, x, 1, result)
    elif x <= a or (a < 12.0 and x < 40.0):
        p = gsl_sf_result_struct()
        status = gamma_inc_P_series(a, x, p)
        if status:
            return status
        if p.val > 0.5:
            return gamma_inc_Q_cf(a, x, result)
        return gamma_inc_complement(p, result)
    elif gamma_inc_use_asymp(a, x):
        return gamma_inc_Q_asymp(a, x, result)
    else:
        return gamma_inc_Q_cf(a, x, result)

def gsl_sf_gamma_inc_e(a, x, result):
    if (((x < 0.0 or gsl_isnan(a)) or gsl_isnan(x)) or a == -_inf) or (a == _inf and x == _inf):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == _inf:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif a == _inf:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x == 0.0:
        if a > 0.0:
            return gsl_sf_gamma_e(a, result)
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif (x >= 0.5 and x > a) and (not gamma_inc_use_temme(a, x)):
        return gamma_inc_upper_tail(a, x, result)
    elif a > 0.0:
        return gamma_inc_upper_gamma_Q(a, x, result)
    else:
        return gamma_inc_upper_recur(a, x, result)

def gsl_sf_gamma_inc_P(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gamma_inc_P_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_gamma_inc_P_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gamma_inc_Q(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gamma_inc_Q_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_gamma_inc_Q_e(a, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gamma_inc(a, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gamma_inc_e(a, x, result)
    if status != 0:
        gsl_error('gsl_sf_gamma_inc_e(a, x, &result)', status)
        return result.val
    return result.val

def gamma_inc_complement(r, result):
    result.val = 1.0 - r.val
    result.err = r.err + 2.220446049250313e-16 * result.val
    return 0

def gamma_inc_P_taylor_x_sum(a, x, temp, err):
    tol = _fdiv(6.661338147750939e-16, a + 1.0)
    l = 3.0
    c = x
    sm = _fdiv(x, a + 3.0)
    while True:
        l += 1.0
        c *= -x / l if l else _fdiv(-x, l)
        t = _fdiv(c, a + l)
        sm += t
        if abs(t) <= tol:
            break
        if l >= 10000.0:
            gsl_error('gamma_inc: series or continued fraction failed to converge', 11)
            return 11
    temp[0][temp[1]] = a * x * ((sm / 6.0 - _fdiv(0.5, a + 2.0)) * x + _fdiv(1.0, a + 1.0))
    err[0][err[1]] = abs(t) + 1.7763568394002505e-15 * abs(temp[0][temp[1]])
    return 0

def gamma_inc_P_taylor_x(a, x, result):
    lg1p = gsl_sf_result_struct()
    temp = [0.0]
    temp_err = [0.0]
    status = gamma_inc_P_taylor_x_sum(a, x, (temp, 0), (temp_err, 0))
    if status:
        return status
    z = a * _log(x)
    status = gsl_sf_lngamma1p_e(a, lg1p)
    if status:
        return status
    g = _exp(-lg1p.val)
    if x < 0.25 and z > -0.13394 or a < x / 2.59:
        em1 = gsl_sf_expm1(z)
        w = 1.0 + em1
        q = (w * temp[0] - em1) * g - (g - 1.0) if (w * temp[0] - em1) * g - (g - 1.0) > 0.0 else 0.0
        p = 1.0 - q
    else:
        w = _pow(x, a)
        p = w * g * (1.0 - temp[0])
    result.val = p
    result.err = abs(p) * (abs(z) * 2.0 * 2.220446049250313e-16 + abs(temp_err[0]) + 3.552713678800501e-15) + abs(p) * lg1p.err + 5e-324
    return 0

def gamma_inc_p_series_sum(a, x, sum, nterms):
    term = 1.0
    s = 1.0
    c = 0.0
    for n in range(1, 10000):
        term *= _fdiv(x, a + float(n))
        y = term - c
        t = s + y
        c = t - s - y
        s = t
        if abs(term) <= 2.220446049250313e-16 * abs(s):
            sum[0][sum[1]] = s
            nterms[0][nterms[1]] = n + 1
            return 0
    else:
        n = max(1, 10000)
    sum[0][sum[1]] = s
    nterms[0][nterms[1]] = n
    gsl_error('gamma_inc: series or continued fraction failed to converge', 11)
    return 11

def gamma_inc_P_series(a, x, result):
    s = [0.0]
    n = [0]
    status = gamma_inc_p_series_sum(a, x, (s, 0), (n, 0))
    if status:
        return status
    result.val = (gamma_inc_rgammax(a, x) / a if a else _fdiv(gamma_inc_rgammax(a, x), a)) * s[0]
    result.err = (n[0] + 16.0) * 2.220446049250313e-16 * abs(result.val) + 5e-324
    return 0

def gamma_inc_rgamma1pm1(a):
    p = _gamma_inc_rgamma1pm1_c[18]
    for k in range(17, 0 - 1, -1):
        p = p * a + _gamma_inc_rgamma1pm1_c[k]
    return p * a

def gamma_inc_Q_small_a(a, x, result):
    j = [0.0]
    jerr = [0.0]
    if x >= 0.8 or (a < 0.25 and x >= 0.5):
        return gamma_inc_Q_cf(a, x, result)
    status = gamma_inc_P_taylor_x_sum(a, x, (j, 0), (jerr, 0))
    if status:
        return status
    if abs(a) < 0.25:
        h = gamma_inc_rgamma1pm1(a)
    else:
        h = gsl_sf_expm1(-gsl_sf_lngamma1p(a))
    z = a * _log(x)
    l = gsl_sf_expm1(z)
    result.val = j[0] * (1.0 + l) * (1.0 + h) - (l + h + l * h)
    result.err = 1.7763568394002505e-15 * (abs(result.val) + abs(j[0]) + abs(l) + abs(h)) + jerr[0] + 5e-324
    return 0

def gamma_inc_cf_g(a, x, g_out):
    tiny = 1e-300
    g = x + 1.0 - a
    if g == 0.0:
        g = tiny
    C = g
    D = 0.0
    for n in range(1, 10000):
        an = -float(n) * (float(n) - a)
        bn = x + 2.0 * n + 1.0 - a
        D = bn + an * D
        if D == 0.0:
            D = tiny
        C = bn + (an / C if C else _fdiv(an, C))
        if C == 0.0:
            C = tiny
        D = 1.0 / D if D else _fdiv(1.0, D)
        delta = C * D
        g *= delta
        if abs(delta - 1.0) <= 2.220446049250313e-16:
            break
    else:
        n = max(1, 10000)
    if n >= 10000:
        gsl_error('gamma_inc: series or continued fraction failed to converge', 11)
        return 11
    n += _idiv(n, 2) + 2
    g = x + 2.0 * n + 1.0 - a
    for k in range(n, 1 - 1, -1):
        g = x + 2.0 * (k - 1) + 1.0 - a - (float(k) * (float(k) - a) / g if g else _fdiv(float(k) * (float(k) - a), g))
    g_out[0][g_out[1]] = g
    return 0

def gamma_inc_Q_cf(a, x, result):
    g = [0.0]
    status = gamma_inc_cf_g(a, x, (g, 0))
    if status:
        return status
    result.val = gamma_inc_rgammax(a, x) / g[0] if g[0] else _fdiv(gamma_inc_rgammax(a, x), g[0])
    result.err = 7.105427357601002e-15 * abs(result.val) + 5e-324
    return 0

def gamma_inc_use_asymp(a, x):
    if a <= 2.0:
        return 0
    elif a < 12.0:
        return x >= 40.0
    else:
        return 1 if x >= 200.0 or (a >= 20.0 and ((x - a) / a if a else _fdiv(x - a, a)) >= 1.5) else 0

def gamma_inc_asymp_sum(a, x, sum_out, nterms):
    term = 1.0
    prev = 1.0
    sum = 1.0
    comp = 0.0
    for n in range(1, 10000):
        term *= (a - float(n)) / x if x else _fdiv(a - float(n), x)
        if abs(term) > prev:
            break
        y = term - comp
        t = sum + y
        comp = t - sum - y
        sum = t
        prev = abs(term)
        if term == 0.0 or abs(term) <= 2.220446049250313e-16 * abs(sum):
            break
    else:
        n = max(1, 10000)
    if n >= 10000:
        gsl_error('gamma_inc: series or continued fraction failed to converge', 11)
        return 11
    sum_out[0][sum_out[1]] = sum
    nterms[0][nterms[1]] = n
    return 0

def gamma_inc_Q_asymp(a, x, result):
    sum = [0.0]
    n = [0]
    status = gamma_inc_asymp_sum(a, x, (sum, 0), (n, 0))
    if status:
        return status
    result.val = (gamma_inc_rgammax(a, x) / x if x else _fdiv(gamma_inc_rgammax(a, x), x)) * sum[0]
    result.err = (n[0] + 16.0) * 2.220446049250313e-16 * abs(result.val) + 5e-324
    return 0

def gamma_inc_xpow_exp_scaled(a, x, S, S_relerr, result):
    lx = _log(x)
    if abs(a * lx) < 700.0 and x < 700.0:
        result.val = _pow(x, a) * _exp(-x) * S
        if abs(result.val) >= 2.2250738585072014e-308 and abs(result.val) <= 1.7976931348623157e+308:
            result.err = (S_relerr + 8.881784197001252e-16) * abs(result.val)
            return 0
    ln2 = gsl_dd(0.6931471805599453, 2.3190468138462996e-17)
    xd = gsl_dd()
    lr = gsl_dd()
    er = gsl_dd()
    j = [0]
    xd.hi = x
    xd.lo = 0.0
    lr = gsl_dd_sub_d(gsl_dd_mul_d(gsl_dd_log(xd), a), x)
    lt = lr.hi + _log(S)
    if lt > 710.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif lt < -745.4400719213812:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    k = _floor(lr.hi / 0.6931471805599453 + 0.5)
    er = gsl_dd_exp(gsl_dd_sub(lr, gsl_dd_mul_d(ln2, k)))
    m = gsl_frexp(S, (j, 0))
    result.val = gsl_ldexp((er.hi + er.lo) * m, _int(k) + j[0])
    if not gsl_finite(result.val):
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif result.val == 0.0:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    result.err = (S_relerr + 4.440892098500626e-16) * abs(result.val) + 5e-324
    return 0

def gamma_inc_upper_tail(a, x, result):
    if gamma_inc_use_asymp(a, x):
        sum = [0.0]
        n = [0]
        status = gamma_inc_asymp_sum(a, x, (sum, 0), (n, 0))
        S = sum[0] / x if x else _fdiv(sum[0], x)
        relerr = (n[0] + 16.0) * 2.220446049250313e-16
    else:
        g = [0.0]
        status = gamma_inc_cf_g(a, x, (g, 0))
        S = 1.0 / g[0] if g[0] else _fdiv(1.0, g[0])
        relerr = 7.105427357601002e-15
    if status:
        return status
    return gamma_inc_xpow_exp_scaled(a, x, S, relerr, result)

def gamma_inc_upper_gamma_Q(a, x, result):
    Q = gsl_sf_result_struct()
    status = gsl_sf_gamma_inc_Q_e(a, x, Q)
    if status:
        return status
    if a < 171.0:
        G = gsl_sf_result_struct()
        status = gsl_sf_gamma_e(a, G)
        if status:
            return status
        result.val = G.val * Q.val
        result.err = abs(G.val) * Q.err + G.err * abs(Q.val) + 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        r = gamma_inc_rgammax(a, x)
        if r == 0.0 or Q.val == 0.0:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        return gamma_inc_xpow_exp_scaled(a, x, Q.val / r if r else _fdiv(Q.val, r), (Q.err / Q.val if Q.val else _fdiv(Q.err, Q.val)) + 2.220446049250313e-16, result)

def gamma_inc_upper_small_e(e, x):
    m = _log(x) - (-0.5772156649015329 if e == 0.0 else gsl_sf_lngamma1p(e) / e if e else _fdiv(gsl_sf_lngamma1p(e), e))
    em = e * m
    f = m if em == 0.0 else m * (gsl_sf_expm1(em) / em if em else _fdiv(gsl_sf_expm1(em), em))
    term = 1.0
    sum = 0.0
    for n in range(1, 10000):
        term *= -x / n if n else _fdiv(-x, n)
        sum += _fdiv(term, e + n)
        if abs(term) < 2.220446049250313e-16 * abs(sum):
            break
    return -gsl_sf_gamma(1.0 + e) * f - (1.0 if e == 0.0 else _pow(x, e)) * sum

def gamma_inc_upper_recur(a, x, result):
    na = _floor(a + 0.5)
    e = a - na
    if a * _log(x) - x - _log(1.0 - a + x) > 709.782712893384:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    n = _int(-na)
    R = gamma_inc_upper_small_e(e, x) * _pow(x, -e) * _exp(x)
    for j in range(n - 1, 0 - 1, -1):
        R = _fdiv(1.0 - x * R, -(a + j))
    return gamma_inc_xpow_exp_scaled(a, x, R, 3.552713678800501e-15, result)

def gamma_inc_use_temme(a, x):
    if a < 12.0 or x <= 0.0:
        return 0
    return -gsl_sf_log1pmx((x - a) / a if a else _fdiv(x - a, a)) <= 0.125

def gamma_inc_temme_eval(a, x, target, result):
    N = 24
    d = x - a
    s = d / a if a else _fdiv(d, a)
    s_lo = gamma_div_rem(d, a, s) / a if a else _fdiv(gamma_div_rem(d, a, s), a)
    phi = -gsl_sf_log1pmx(s) + _fdiv(s, 1.0 + s) * s_lo if -gsl_sf_log1pmx(s) + _fdiv(s, 1.0 + s) * s_lo > 0.0 else 0.0
    eta = -_sqrt(2.0 * phi) if x < a else _sqrt(2.0 * phi)
    aphi = a * phi
    z = _sqrt(aphi)
    c = _fdiv(1.0, _sqrt(6.283185307179586 * a))
    sigma = 1.0 if target == 1 else -1.0
    beta = [0.0] * 27
    for n in range(N + 1, N + 2 + 1):
        beta[n] = 0.0
    for n in range(N, 0 - 1, -1):
        beta[n] = ((n + 2.0) * beta[n + 2] / a if a else _fdiv((n + 2.0) * beta[n + 2], a)) + _gamma_inc_temme_eval_gamma_inc_temme_d[n + 1]
    sum = beta[N]
    for n in range(N - 1, 0 - 1, -1):
        sum = sum * eta + beta[n]
    sum *= _fdiv(a, a + beta[1])
    last = abs(beta[N] * _pow(abs(eta), float(N)))
    if (target == 1) == (x >= a):
        bracket = 0.5 * gsl_sf_erfcx(z) + sigma * c * sum
        errfac = c * (last + 1.4210854715202004e-14 * abs(sum))
        m = [0.0]
        dm = [0.0]
        k = [0]
        if gamma_inc_exp_aphi(a, x, 0.0, (m, 0), (dm, 0), (k, 0)):
            v = gsl_dd_two_prod(m[0], bracket)
            value = gsl_ldexp(v.hi + (v.lo + v.hi * dm[0]), k[0])
            err = gsl_ldexp(m[0] * errfac, k[0])
        else:
            w = gsl_dd_mul_d(gamma_inc_phi_dd(a, x), a)
            e = _exp(-w.hi) * (1.0 - w.lo)
            value = e * bracket
            err = e * errfac
    else:
        e = _exp(-aphi)
        value = 0.5 * gsl_sf_erfc(-z) + sigma * e * c * sum
        err = e * c * (last + 1.4210854715202004e-14 * abs(sum))
    result.val = value
    result.err = 8.881784197001252e-16 * abs(value) + err + 5e-324
    return 0

def gamma_inc_log_ratio_m_ratio_p1(a, x):
    t = gsl_dd()
    lg = gsl_dd()
    nt = gsl_dd()
    one = gsl_dd()
    t.hi = x
    t.lo = 0.0
    t = gsl_dd_div_d(t, a)
    lg = gsl_dd_log(t)
    nt.hi = -t.hi
    nt.lo = -t.lo
    one.hi = 1.0
    one.lo = 0.0
    return gsl_dd_add(gsl_dd_add(lg, nt), one)

def gamma_inc_phi_dd(a, x):
    s = dd_div_diff(a, x)
    return gsl_dd_sub(s, gsl_dd_log1p(s))

def gamma_inc_exp_aphi(a, x, c, m_out, dm_out, k_out):
    d = gsl_dd_two_sum(a, -x)
    return gamma_pow_exp_scaled(a, x, d.hi, d.lo + c, m_out, dm_out, k_out)

def gamma_inc_rgammax_large(a, x):
    E = gamma_stirling_delta(a)
    m = [0.0]
    dm = [0.0]
    k = [0]
    if gamma_inc_exp_aphi(a, x, -E, (m, 0), (dm, 0), (k, 0)):
        v = gsl_dd_two_prod(m[0], _sqrt(a * 0.15915494309189535))
        return gsl_ldexp(v.hi + (v.lo + v.hi * dm[0]), k[0])
    q = gsl_dd()
    aq = gsl_dd()
    w = gsl_dd()
    if x >= 0.5 * a and x <= 2.0 * a:
        q = gsl_dd_mul_d(gamma_inc_phi_dd(a, x), -1.0)
    else:
        q = gamma_inc_log_ratio_m_ratio_p1(a, x)
    aq = gsl_dd_mul_d(q, a)
    w = gsl_dd_sub_d(aq, E)
    if w.hi > _log(2.2250738585072014e-308) + 8.0:
        ew = _exp(w.hi) * _exp(w.lo)
        return _sqrt(a / 6.283185307179586) * ew
    else:
        base = 0.5 * _log(a) - 0.9189385332046728
        z = gsl_dd_add_d(w, base)
        return _exp(z.hi) * _exp(z.lo)

def gamma_inc_rgammax(a, x):
    if a <= 0.0 or x < 0.0:
        return _nan
    if x == 0.0:
        return 0.0
    if a > 20.0:
        return gamma_inc_rgammax_large(a, x)
    if x > 700.0:
        if x >= 2000.0:
            return 0.0
        k = _floor(x / 0.6931471805599453 + 0.5)
        r = x - k * 0.6931471803691238 - k * 1.9082149292705877e-10
        v = _pow(x, a) * _exp(-r)
        if a < 0.25:
            v *= a + a * gamma_inc_rgamma1pm1(a)
        else:
            v = _fdiv(v, gsl_sf_gamma(a))
        return gsl_ldexp(v, -_int(k))
    if a < 0.25:
        return _pow(x, a) * _exp(-x) * (a + a * gamma_inc_rgamma1pm1(a))
    return _fdiv(_pow(x, a) * _exp(-x), gsl_sf_gamma(a))

def dd_div_diff(a, x):
    d = gsl_dd()
    d.hi = x - a
    d.lo = 0.0
    return gsl_dd_div_d(d, a)
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div_d, gsl_dd_exp, gsl_dd_log, gsl_dd_log1p, gsl_dd_mul_d, gsl_dd_sub, gsl_dd_sub_d, gsl_dd_two_prod, gsl_dd_two_sum
from ..._err import gsl_error
from ...sys.infnan import gsl_finite, gsl_isnan
from ...sys.ldfrexp import gsl_frexp, gsl_ldexp
from ...specfunc.erf_.erfc import gsl_sf_erfc
from ...specfunc.erf_.erfcx import gsl_sf_erfcx
from ...specfunc.exp_.expm1 import gsl_sf_expm1
from ...specfunc.gamma_.gamma import gsl_sf_gamma, gsl_sf_gamma_e
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma1p, gsl_sf_lngamma1p_e
from ...specfunc.log_.log1pmx import gsl_sf_log1pmx
