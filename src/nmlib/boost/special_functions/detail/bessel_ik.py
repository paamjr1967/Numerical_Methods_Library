"""bessel_ik

Copyright (c) 2006 Xiaogang Zhang
Copyright (c) 2024 Matt Borland

Translated from boost/math/special_functions/detail/bessel_ik.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *
from ..._own import _sign, _signbit

class cyl_bessel_i_small_z():
    def __init__(self, v_, z_):
        self.k = 0
        self.v = v_
        self.mult = (z_ * z_)/4.0
        self.term = 0.0
        self.term = 1.0
    def __call__(self):
        result = self.term
        self.k += 1
        self.term *= _div(self.mult, float(self.k))
        self.term = _div(self.term, float(self.k) + self.v)
        return result
def bessel_i_small_z_series(v, x):
    prefix = 0.0
    if v < 170.0:
        prefix = _div(_pow(x/2.0, v), tgamma_5(v + 1.0))
    else:
        prefix = v * _log(x/2.0) - lgamma_4(v + 1.0)
        prefix = _exp(prefix)
    if prefix == 0.0:
        return prefix
    s = cyl_bessel_i_small_z(v, x)
    max_iter = [1000000]
    result = sum_series_32(s, 2.220446049250313e-16, (max_iter, 0))
    check_series_iterations('boost::math::bessel_j_small_z_series<%1%>(%1%,%1%)', max_iter[0])
    return prefix * result
def temme_ik(v, x, result_K, K1):
    f = 0.0
    h = 0.0
    p = 0.0
    q = 0.0
    coef = 0.0
    sum_ = 0.0
    sum1 = 0.0
    tolerance = 0.0
    a = 0.0
    b = 0.0
    c = 0.0
    d = 0.0
    sigma = 0.0
    gamma1 = 0.0
    gamma2 = 0.0
    k = 0
    gp = tgamma1pm1(v)
    gm = tgamma1pm1(-v)
    a = _log(x/2.0)
    b = _exp(v * a)
    sigma = -a * v
    c = 1.0 if abs(v) < 2.220446049250313e-16 else _div(sin_pi(v), v * 3.141592653589793)
    d = 1.0 if abs(sigma) < 2.220446049250313e-16 else _div(_sinh(sigma), sigma)
    gamma1 = -0.5772156649015329 if abs(v) < 2.220446049250313e-16 else _div(0.5, v) * (gp - gm) * c
    gamma2 = ((2.0 + gp + gm) * c)/2.0
    p = _div(gp + 1.0, 2.0 * b)
    q = ((1.0 + gm) * b)/2.0
    f = _div(_cosh(sigma) * gamma1 + d * -a * gamma2, c)
    h = p
    coef = 1.0
    sum_ = coef * f
    sum1 = coef * h
    tolerance = 2.220446049250313e-16
    k = 1
    while k < 1000000:
        f = _div(float(k) * f + p + q, float(k * k) - v * v)
        p = _div(p, float(k) - v)
        q = _div(q, float(k) + v)
        h = p - float(k) * f
        coef *= _div(x * x, float(4 * k))
        sum_ += coef * f
        sum1 += coef * h
        if abs(coef * f) < abs(sum_) * tolerance:
            break
        k += 1
    check_series_iterations('boost::math::bessel_ik<%1%>(%1%,%1%) in temme_ik', k)
    result_K[0][result_K[1]] = sum_
    K1[0][K1[1]] = _div(2.0 * sum1, x)
    return 0
def CF1_ik(v, x, fv):
    C = 0.0
    D = 0.0
    f = 0.0
    a = 0.0
    b = 0.0
    delta = 0.0
    tiny = 0.0
    tolerance = 0.0
    k = 0
    tolerance = 4.440892098500626e-16
    tiny = _sqrt(2.2250738585072014e-308)
    C = f = tiny
    D = 0.0
    k = 1
    while k < 1000000:
        a = 1.0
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
        if abs(delta - 1.0) <= tolerance:
            break
        k += 1
    check_series_iterations('boost::math::bessel_ik<%1%>(%1%,%1%) in CF1_ik', k)
    fv[0][fv[1]] = f
    return 0
def CF2_ik(v, x, Kv, Kv1, Kv_scaled, Kv1_scaled):
    S = 0.0
    C = 0.0
    Q = 0.0
    D = 0.0
    f = 0.0
    a = 0.0
    b = 0.0
    q = 0.0
    delta = 0.0
    tolerance = 0.0
    current = 0.0
    prev = 0.0
    k = 0
    tolerance = 2.220446049250313e-16
    a = v * v - 0.25
    b = 2.0 * (x + 1.0)
    D = _div(1.0, b)
    f = delta = D
    prev = 0.0
    current = 1.0
    Q = C = -a
    S = 1.0 + Q * delta
    k = 2
    while k < 1000000:
        a -= float(2 * ((k - 1) & 0xffffffffffffffff))
        b += 2.0
        D = _div(1.0, b + a * D)
        delta *= b * D - 1.0
        f += delta
        q = _div(prev - (b - 2.0) * current, a)
        prev = current
        current = q
        C *= _div(-a, float(k))
        Q += C * q
        S += Q * delta
        if q < 2.220446049250313e-16:
            C *= q
            prev = _div(prev, q)
            current = _div(current, q)
            q = 1.0
        if abs(Q * delta) < abs(S) * tolerance:
            break
        k += 1
    check_series_iterations('boost::math::bessel_ik<%1%>(%1%,%1%) in CF2_ik', k)
    ratio = _div(0.5 + v + x + (v * v - 0.25) * f, x)
    if -x < log_min_value():
        Kv[0][Kv[1]] = _exp(0.5 * _log(_div(3.141592653589793, 2.0 * x)) - x - _log(S))
    else:
        Kv[0][Kv[1]] = _div(_sqrt(_div(3.141592653589793, 2.0 * x)) * _exp(-x), S)
    Kv1[0][Kv1[1]] = Kv[0][Kv[1]] * ratio
    if Kv[0][Kv[1]] < 2.2250738585072014e-308 or Kv1[0][Kv1[1]] < 2.2250738585072014e-308:
        Kv_scaled[0][Kv_scaled[1]] = _div(_div(_sqrt(1.5707963267948966), _sqrt(x)), S)
        Kv1_scaled[0][Kv1_scaled[1]] = Kv_scaled[0][Kv_scaled[1]] * ratio
    return 0
def bessel_ik(v, x, result_I, result_K, kind):
    u = 0.0
    Iv = 0.0
    Kv = 0.0
    Kv1 = 0.0
    Ku = [0.0]
    Ku1 = [0.0]
    Ku_scaled = [0.0]
    Ku1_scaled = [0.0]
    fv = [0.0]
    W = 0.0
    current = 0.0
    prev = 0.0
    next_ = 0.0
    reflect = False
    use_scaled_k = False
    n = 0
    k = 0
    org_kind = kind
    function = 'boost::math::bessel_ik<%1%>(%1%,%1%)'
    if v < 0.0:
        reflect = True
        v = -v
        kind = kind | 2
    scale = 1.0
    scale_sign = 1.0
    exp2_scale = 0
    n = iround(v) & 0xffffffff
    u = v - float(n)
    if kind & 1 == 0 and _div(abs(4.0 * v * v - 25.0), 8.0 * x) < 0.0001220703125:
        Iv = _nan
        mu = 4.0 * v * v
        eight_z = 8.0 * x
        Kv = 1.0 + _div(mu - 1.0, eight_z) + _div((mu - 1.0) * (mu - 9.0), 2.0 * eight_z * eight_z) + _div((mu - 1.0) * (mu - 9.0) * (mu - 25.0), 6.0 * eight_z * eight_z * eight_z)
        Kv *= _div(_exp(-x) * 1.772453850905516, _sqrt(2.0 * x))
    else:
        W = _div(1.0, x)
        if x <= 2.0:
            temme_ik(u, x, (Ku, 0), (Ku1, 0))
        else:
            CF2_ik(u, x, (Ku, 0), (Ku1, 0), (Ku_scaled, 0), (Ku1_scaled, 0))
        use_scaled_k = (kind & 1 == 0 and x > 2.0) and (Ku[0] < 2.2250738585072014e-308 or Ku1[0] < 2.2250738585072014e-308)
        prev = Ku_scaled[0] if use_scaled_k else Ku[0]
        current = Ku1_scaled[0] if use_scaled_k else Ku1[0]
        k = 1
        while k <= n:
            fact = _div(2.0 * (u + float(k)), x)
            will_overflow = 1.7976931348623157e+308 * (1.0 - fact) > abs(prev) if fact < 1.0 else False
            if not will_overflow and _div(1.7976931348623157e+308 - abs(prev), fact) < abs(current):
                if use_scaled_k:
                    e2 = [0]
                    _frexp(current, (e2, 0))
                    prev = _ldexp(prev, -e2[0])
                    current = _ldexp(current, -e2[0])
                    exp2_scale += e2[0]
                else:
                    prev = _div(prev, current)
                    scale = _div(scale, current)
                    scale_sign *= float(-1 if _signbit(current) != 0 else 1)
                    current = 1.0
            next_ = fact * current + prev
            prev = current
            current = next_
            k += 1
        Kv = prev
        Kv1 = current
        if (kind & 1) != 0:
            lim = _div(4.0 * v * v + 10.0, 8.0 * x)
            lim *= lim
            lim *= lim
            lim = lim/24.0
            if lim < 2.220446049250313e-15 and x > 100.0:
                Iv = asymptotic_bessel_i_large_x(v, x)
            elif v > 0.0 and _div(x, v) < 0.25:
                Iv = bessel_i_small_z_series(v, x)
            else:
                CF1_ik(v, x, (fv, 0))
                Iv = _div(scale * W, Kv * fv[0] + Kv1)
        else:
            Iv = _nan
    if reflect and (kind & 1) != 0:
        z = u + float(n % 2)
        fact2 = 0.6366197723675814 * (sin_pi(z) * Kv)
        if fact2 == 0.0:
            result_I[0][result_I[1]] = Iv
        elif 1.7976931348623157e+308 * scale < fact2:
            result_I[0][result_I[1]] = float(_sign(fact2)) * scale_sign * _raise_overflow_error(function, None) if (org_kind & 1) != 0 else 0.0
        else:
            result_I[0][result_I[1]] = Iv + _div(fact2, scale)
    else:
        result_I[0][result_I[1]] = Iv
    if use_scaled_k:
        e2_2 = [0]
        m = _frexp(Kv, (e2_2, 0))
        exp2_scale += e2_2[0]
        xr = x
        parts = 1
        while -xr < log_min_value():
            xr = xr/2.0
            parts *= 2
        factor = _exp(-xr)
        result = m
        e_rem = exp2_scale
        overflow = False
        for i in range(parts):
            e_i = _idiv(e_rem, parts - i)
            e_rem -= e_i
            term = _ldexp(factor, e_i)
            if result > _div(1.7976931348623157e+308, term):
                overflow = True
                break
            result *= term
        result_K[0][result_K[1]] = (_raise_overflow_error(function, None) if (org_kind & 2) != 0 else 0.0) if overflow else result
    elif 1.7976931348623157e+308 * scale < Kv:
        result_K[0][result_K[1]] = float(_sign(Kv)) * scale_sign * _raise_overflow_error(function, None) if (org_kind & 2) != 0 else 0.0
    else:
        result_K[0][result_K[1]] = _div(Kv, scale)
    return 0

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import check_series_iterations
from ...special_functions.detail.bessel_jy_asym import asymptotic_bessel_i_large_x
from ...special_functions.gamma import lgamma_4, tgamma1pm1, tgamma_5
from ...special_functions.round import iround
from ...special_functions.sin_pi import sin_pi
from ...tools.precision import log_min_value
from ...tools.series import sum_series_32
