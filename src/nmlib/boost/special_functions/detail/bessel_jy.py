"""bessel_jy

Copyright (c) 2006 Xiaogang Zhang

Translated from boost/math/special_functions/detail/bessel_jy.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _sign

def hankel_PQ(v, x, p, q):
    tolerance = 4.440892098500626e-16
    p[0][p[1]] = 1.0
    q[0][q[1]] = 0.0
    k = 1.0
    z8 = 8.0 * x
    sq = 1.0
    mu = 4.0 * v * v
    term = 1.0
    ok = True
    while True:
        term *= _div(mu - sq * sq, k * z8)
        q[0][q[1]] += term
        k += 1.0
        sq += 2.0
        mult = _div(sq * sq - mu, k * z8)
        ok = abs(mult) < 0.5
        term *= mult
        p[0][p[1]] += term
        k += 1.0
        sq += 2.0
        if not (abs(term) > tolerance * p[0][p[1]] and ok): break
    return ok
def temme_jy(v, x, Y, Y1):
    g = 0.0
    h = 0.0
    p = 0.0
    q = 0.0
    f = 0.0
    coef = 0.0
    sum_ = 0.0
    sum1 = 0.0
    tolerance = 0.0
    a = 0.0
    d = 0.0
    e = 0.0
    sigma = 0.0
    k = 0
    gp = tgamma1pm1(v)
    gm = tgamma1pm1(-v)
    spv = sin_pi(v)
    spv2 = sin_pi(v/2.0)
    xp = _pow(x/2.0, v)
    a = _log(x/2.0)
    sigma = -a * v
    d = 1.0 if abs(sigma) < 2.220446049250313e-16 else _div(_sinh(sigma), sigma)
    e = (v * 3.141592653589793 * 3.141592653589793)/2.0 if abs(v) < 2.220446049250313e-16 else _div(2.0 * spv2 * spv2, v)
    g1 = -0.5772156649015329 if v == 0.0 else _div(gp - gm, (1.0 + gp) * (1.0 + gm) * 2.0 * v)
    g2 = _div(2.0 + gp + gm, (1.0 + gp) * (1.0 + gm) * 2.0)
    vspv = 0.3183098861837907 if abs(v) < 2.220446049250313e-16 else _div(v, spv)
    f = (g1 * _cosh(sigma) - g2 * a * d) * 2.0 * vspv
    p = _div(vspv, xp * (1.0 + gm))
    q = _div(vspv * xp, 1.0 + gp)
    g = f + e * q
    h = p
    coef = 1.0
    sum_ = coef * g
    sum1 = coef * h
    v2 = v * v
    coef_mult = (-x * x)/4.0
    tolerance = 2.220446049250313e-16
    k = 1
    while k < 1000000:
        f = _div(float(k) * f + p + q, float(k * k) - v2)
        p = _div(p, float(k) - v)
        q = _div(q, float(k) + v)
        g = f + e * q
        h = p - float(k) * g
        coef *= _div(coef_mult, float(k))
        sum_ += coef * g
        sum1 += coef * h
        if abs(coef * g) < abs(sum_) * tolerance:
            break
        k += 1
    check_series_iterations('boost::math::bessel_jy<%1%>(%1%,%1%) in temme_jy', k)
    Y[0][Y[1]] = -sum_
    Y1[0][Y1[1]] = _div(-2.0 * sum1, x)
    return 0
def CF1_jy(v, x, fv, sign):
    C = 0.0
    D = 0.0
    f = 0.0
    a = 0.0
    b = 0.0
    delta = 0.0
    tiny = 0.0
    tolerance = 0.0
    k = 0
    s = 1
    tolerance = 4.440892098500626e-16
    tiny = _sqrt(2.2250738585072014e-308)
    C = f = tiny
    D = 0.0
    k = 1
    while k < 100000000:
        a = -1.0
        b = _div(2.0 * (v + float(k)), x)
        C = b + _div(a, C)
        D = b + a * D
        if C == 0.0:
            C = tiny
        if D == 0.0:
            D = tiny
        D = _div(1.0, D)
        delta = C * D
        f *= delta
        if D < 0.0:
            s = -s
        if abs(delta - 1.0) < tolerance:
            break
        k += 1
    check_series_iterations('boost::math::bessel_jy<%1%>(%1%,%1%) in CF1_jy', k//100)
    fv[0][fv[1]] = -f
    sign[0][sign[1]] = s
    return 0
def CF2_jy(v, x, p, q):
    Cr = 0.0
    Ci = 0.0
    Dr = 0.0
    Di = 0.0
    fr = 0.0
    fi = 0.0
    a = 0.0
    br = 0.0
    bi = 0.0
    delta_r = 0.0
    delta_i = 0.0
    temp = 0.0
    tiny = 0.0
    k = 0
    tolerance = 4.440892098500626e-16
    tiny = _sqrt(2.2250738585072014e-308)
    Cr = fr = _div(-0.5, x)
    Ci = fi = 1.0
    v2 = v * v
    a = _div(0.25 - v2, x)
    br = 2.0 * x
    bi = 2.0
    temp = Cr * Cr + 1.0
    Ci = bi + _div(a * Cr, temp)
    Cr = br + _div(a, temp)
    Dr = br
    Di = bi
    if abs(Cr) + abs(Ci) < tiny:
        Cr = tiny
    if abs(Dr) + abs(Di) < tiny:
        Dr = tiny
    temp = Dr * Dr + Di * Di
    Dr = _div(Dr, temp)
    Di = _div(-Di, temp)
    delta_r = Cr * Dr - Ci * Di
    delta_i = Ci * Dr + Cr * Di
    temp = fr
    fr = temp * delta_r - fi * delta_i
    fi = temp * delta_i + fi * delta_r
    k = 2
    while k < 1000000:
        a = float(k) - 0.5
        a *= a
        a -= v2
        bi += 2.0
        temp = Cr * Cr + Ci * Ci
        Cr = br + _div(a * Cr, temp)
        Ci = bi - _div(a * Ci, temp)
        Dr = br + a * Dr
        Di = bi + a * Di
        if abs(Cr) + abs(Ci) < tiny:
            Cr = tiny
        if abs(Dr) + abs(Di) < tiny:
            Dr = tiny
        temp = Dr * Dr + Di * Di
        Dr = _div(Dr, temp)
        Di = _div(-Di, temp)
        delta_r = Cr * Dr - Ci * Di
        delta_i = Ci * Dr + Cr * Di
        temp = fr
        fr = temp * delta_r - fi * delta_i
        fi = temp * delta_i + fi * delta_r
        if abs(delta_r - 1.0) + abs(delta_i) < tolerance:
            break
        k += 1
    check_series_iterations('boost::math::bessel_jy<%1%>(%1%,%1%) in CF2_jy', k)
    p[0][p[1]] = fr
    q[0][q[1]] = fi
    return 0
def bessel_jy(v, x, J, Y, kind):
    u = 0.0
    Jv = 0.0
    Ju = 0.0
    Yv = 0.0
    Yv1 = 0.0
    Yu = [0.0]
    Yu1 = [0.0]
    fv = [0.0]
    fu = 0.0
    W = 0.0
    p = [0.0]
    q = [0.0]
    gamma = 0.0
    current = 0.0
    prev = 0.0
    next_ = 0.0
    reflect = False
    n = 0
    k = 0
    s = [0]
    org_kind = kind
    cp = 0.0
    sp = 0.0
    function = 'boost::math::bessel_jy<%1%>(%1%,%1%)'
    if v < 0.0:
        reflect = True
        v = -v
    if v > 2147483647.0:
        J[0][J[1]] = _wr((Y[0], Y[1]), _raise_evaluation_error(function, 'Order of Bessel function is too large to evaluate: got %1%', v))
        return 1
    n = iround(v) & 0xffffffff
    u = v - float(n)
    if reflect:
        z = u + float(n % 2)
        cp = cos_pi(z)
        sp = sin_pi(z)
        if u != 0.0:
            kind = 3
    if x == 0.0:
        if v == 0.0:
            J[0][J[1]] = 1.0
        elif u == 0.0 or not reflect:
            J[0][J[1]] = 0.0
        elif (kind & 1) != 0:
            J[0][J[1]] = _raise_domain_error(function, 'Value of Bessel J_v(x) is complex-infinity at %1%', x)
        else:
            J[0][J[1]] = _nan
        if kind & 2 == 0:
            Y[0][Y[1]] = _nan
        return 1
    W = _div(2.0, x * 3.141592653589793)
    Yv_scale = [1.0]
    kind_does_not_need_y = kind & 2 == 0
    if kind_does_not_need_y and (x < 5.0 or v > (x * x)/4.0):
        Jv = bessel_j_small_z_series(v, x)
        Yv = _nan
    elif (x < 1.0 and u != 0.0) and _log(1.1102230246251565e-16) > v * _log(_div(x/2.0 * (x/2.0), v)):
        if (kind & 1) != 0:
            Jv = bessel_j_small_z_series(v, x)
        else:
            Jv = _nan
        if ((org_kind & 2) != 0 and (not reflect or cp != 0.0)) or ((org_kind & 1) != 0 and (reflect and sp != 0.0)):
            Yv = bessel_y_small_z_series(v, x, (Yv_scale, 0))
        else:
            Yv = _nan
    elif u == 0.0 and x < 2.220446049250313e-16:
        if (kind & 1) != 0:
            Jv = bessel_j_small_z_series(v, x)
        else:
            Jv = _nan
        if ((org_kind & 2) != 0 and (not reflect or cp != 0.0)) or ((org_kind & 1) != 0 and (reflect and sp != 0.0)):
            Yv = bessel_yn_small_z(_s32(n), x, (Yv_scale, 0))
        else:
            Yv = _nan
    elif asymptotic_bessel_large_x_limit_2(v, x):
        if (kind & 2) != 0:
            Yv = asymptotic_bessel_y_large_x_2(v, x)
        else:
            Yv = _nan
        if (kind & 1) != 0:
            Jv = asymptotic_bessel_j_large_x_2(v, x)
        else:
            Jv = _nan
    elif x > 8.0 and hankel_PQ(v, x, (p, 0), (q, 0)):
        mod_v = _fmod(v/2.0 + 0.25, 2.0)
        sx = _sin(x)
        cx = _cos(x)
        sv = sin_pi(mod_v)
        cv = cos_pi(mod_v)
        sc = sx * cv - sv * cx
        cc = cx * cv + sx * sv
        chi = _div(1.4142135623730951, 1.772453850905516 * _sqrt(x))
        Yv = chi * (p[0] * sc + q[0] * cc)
        Jv = chi * (p[0] * cc - q[0] * sc)
    elif x <= 2.0:
        if temme_jy(u, x, (Yu, 0), (Yu1, 0)) != 0:
            J[0][J[1]] = _wr((Y[0], Y[1]), Yu[0])
            return 1
        prev = Yu[0]
        current = Yu1[0]
        scale = 1.0
        check_series_iterations(function, n)
        k = 1
        while k <= n:
            fact = _div(2.0 * (u + float(k)), x)
            if _div(1.7976931348623157e+308 - abs(prev), fact) < abs(current):
                scale = _div(scale, current)
                prev = _div(prev, current)
                current = 1.0
            next_ = fact * current - prev
            prev = current
            current = next_
            k += 1
        Yv = prev
        Yv1 = current
        if (kind & 1) != 0:
            CF1_jy(v, x, (fv, 0), (s, 0))
            Jv = _div(scale * W, Yv * fv[0] - Yv1)
        else:
            Jv = _nan
        Yv_scale[0] = scale
    else:
        ratio = 0.0
        CF1_jy(v, x, (fv, 0), (s, 0))
        init = _sqrt(2.2250738585072014e-308)
        prev = fv[0] * float(s[0]) * init
        current = float(s[0]) * init
        if v < 170.0:
            check_series_iterations(function, n)
            k = n
            while k > 0:
                next_ = _div(2.0 * (u + float(k)) * current, x) - prev
                if next_ == 0.0:
                    next_ = (prev * 2.220446049250313e-16)/2.0
                prev = current
                current = next_
                k = (k - 1) & 0xffffffff
            ratio = _div(float(s[0]) * init, current)
            fu = _div(prev, current)
        else:
            check_series_iterations(function, n)
            over = False
            k = n
            while k > 0:
                t = _div(2.0 * (u + float(k)), x)
                if t > 1.0 and _div(1.7976931348623157e+308, t) < current:
                    over = True
                    break
                next_ = t * current - prev
                prev = current
                current = next_
                k = (k - 1) & 0xffffffff
            if not over:
                ratio = _div(float(s[0]) * init, current)
                fu = _div(prev, current)
            else:
                ratio = 0.0
                fu = 1.0
        CF2_jy(u, x, (p, 0), (q, 0))
        t2 = _div(u, x) - fu
        gamma = _div(p[0] - t2, q[0])
        if gamma == 0.0:
            gamma = _div(u * 2.220446049250313e-16, x)
        Ju = float(_sign(current)) * _sqrt(_div(W, q[0] + gamma * (p[0] - t2)))
        Jv = Ju * ratio
        Yu[0] = gamma * Ju
        Yu1[0] = Yu[0] * (_div(u, x) - p[0] - _div(q[0], gamma))
        if (kind & 2) != 0:
            prev = Yu[0]
            current = Yu1[0]
            check_series_iterations(function, n)
            k = 1
            while k <= n:
                fact2 = _div(2.0 * (u + float(k)), x)
                if _div(1.7976931348623157e+308 - abs(prev), fact2) < abs(current):
                    prev = _div(prev, current)
                    Yv_scale[0] = _div(Yv_scale[0], current)
                    current = 1.0
                next_ = fact2 * current - prev
                prev = current
                current = next_
                k += 1
            Yv = prev
        else:
            Yv = _nan
    if reflect:
        if sp != 0.0 and 1.7976931348623157e+308 * abs(Yv_scale[0]) < abs(sp * Yv):
            J[0][J[1]] = float(-_sign(sp) * _sign(Yv) * (_sign(Yv_scale[0]) if Yv_scale[0] != 0.0 else 1)) * _raise_overflow_error(function, None) if (org_kind & 1) != 0 else 0.0
        else:
            J[0][J[1]] = cp * Jv - (0.0 if sp == 0.0 else _div(sp * Yv, Yv_scale[0]))
        if cp != 0.0 and 1.7976931348623157e+308 * abs(Yv_scale[0]) < abs(cp * Yv):
            Y[0][Y[1]] = float(-_sign(cp) * _sign(Yv) * (_sign(Yv_scale[0]) if Yv_scale[0] != 0.0 else 1)) * _raise_overflow_error(function, None) if (org_kind & 2) != 0 else 0.0
        else:
            Y[0][Y[1]] = (sp * Jv if sp != 0.0 else 0.0) + (0.0 if cp == 0.0 else _div(cp * Yv, Yv_scale[0]))
    else:
        J[0][J[1]] = Jv
        if 1.7976931348623157e+308 * abs(Yv_scale[0]) < abs(Yv):
            Y[0][Y[1]] = float(_sign(Yv) * _sign(Yv_scale[0])) * _raise_overflow_error(function, None) if (org_kind & 2) != 0 else 0.0
        else:
            Y[0][Y[1]] = _div(Yv, Yv_scale[0])
    return 0

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.cos_pi import cos_pi
from ...special_functions.detail.bessel_jy_asym import asymptotic_bessel_j_large_x_2, asymptotic_bessel_large_x_limit_2, asymptotic_bessel_y_large_x_2
from ...special_functions.detail.bessel_jy_series import bessel_j_small_z_series, bessel_y_small_z_series, bessel_yn_small_z
from ...special_functions.gamma import tgamma1pm1
from ...special_functions.round import iround
from ...special_functions.sin_pi import sin_pi
