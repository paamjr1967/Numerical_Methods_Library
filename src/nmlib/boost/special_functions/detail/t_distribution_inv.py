"""t_distribution_inv

Copyright John Maddock 2007.
Copyright Paul A. Bristow 2007

Translated from boost/math/special_functions/detail/t_distribution_inv.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from ..._rt import *

def inverse_students_t_hill(ndf, u):
    a = 0.0
    b = 0.0
    c = 0.0
    d = 0.0
    q = 0.0
    x = 0.0
    y = 0.0
    if ndf > 1.0000000200408773e+20:
        return -erfc_inv(2.0 * u) * 1.4142135623730951
    a = _div(1.0, ndf - 0.5)
    b = _div(48.0, a * a)
    c = ((_div(20700.0 * a, b) - 98.0) * a - 16.0) * a + 96.36000061035156
    d = (_div(_div(94.5, b + c) - 3.0, b) + 1.0) * _sqrt((a * 3.141592653589793)/2.0) * ndf
    y = _pow(d * 2.0 * u, _div(2.0, ndf))
    if y > 0.05000000074505806 + a:
        x = -erfc_inv(2.0 * u) * 1.4142135623730951
        y = x * x
        if ndf < 5.0:
            c += 0.30000001192092896 * (ndf - 4.5) * (x + 0.6000000238418579)
        c += (((0.05000000074505806 * d * x - 5.0) * x - 7.0) * x - 2.0) * x + b
        y = (_div(_div(((0.4000000059604645 * y + 6.300000190734863) * y + 36.0) * y + 94.5, c) - y - 3.0, b) + 1.0) * x
        y = expm1(a * y * y)
    else:
        y = _div(((_div(1.0, (_div(ndf + 6.0, ndf * y) - 0.08900000154972076 * d - 0.8220000267028809) * (ndf + 2.0) * 3.0) + _div(0.5, ndf + 4.0)) * y - 1.0) * (ndf + 1.0), ndf + 2.0) + _div(1.0, y)
    q = _sqrt(ndf * y)
    return -q
def inverse_students_t_tail_series(df, v):
    w = tgamma_delta_ratio(df/2.0, 0.5) * _sqrt(df * 3.141592653589793) * v
    np2 = df + 2.0
    np4 = df + 4.0
    np6 = df + 6.0
    d = [1.0] + [0.0]*6
    d[1] = _div(-(df + 1.0), 2.0 * np2)
    np2 *= df + 2.0
    d[2] = _div(-df * (df + 1.0) * (df + 3.0), 8.0 * np2 * np4)
    np2 *= df + 2.0
    d[3] = _div(-df * (df + 1.0) * (df + 5.0) * ((3.0 * df + 7.0) * df - 2.0), 48.0 * np2 * np4 * np6)
    np2 *= df + 2.0
    np4 *= df + 4.0
    d[4] = _div(-df * (df + 1.0) * (df + 7.0) * (((((15.0 * df + 154.0) * df + 465.0) * df + 286.0) * df - 336.0) * df + 64.0), 384.0 * np2 * np4 * np6 * (df + 8.0))
    np2 *= df + 2.0
    d[5] = _div(-df * (df + 1.0) * (df + 3.0) * (df + 9.0) * ((((((35.0 * df + 452.0) * df + 1573.0) * df + 600.0) * df - 2020.0) * df + 928.0) * df - 128.0), 1280.0 * np2 * np4 * np6 * (df + 8.0) * (df + 10.0))
    np2 *= df + 2.0
    np4 *= df + 4.0
    np6 *= df + 6.0
    d[6] = _div(-df * (df + 1.0) * (df + 11.0) * (((((((((((945.0 * df + 31506.0) * df + 425858.0) * df + 2980236.0) * df + 11266745.0) * df + 20675018.0) * df + 7747124.0) * df - 22574632.0) * df - 8565600.0) * df + 18108416.0) * df - 7099392.0) * df + 884736.0), 46080.0 * np2 * np4 * np6 * (df + 8.0) * (df + 10.0) * (df + 12.0))
    rn = _sqrt(df)
    div = _pow(rn * w, _div(1.0, df))
    power = div * div
    result = evaluate_polynomial_5(d, power)
    result *= rn
    result = _div(result, div)
    return -result
def inverse_students_t_body_series(df, u):
    v = tgamma_delta_ratio(df/2.0, 0.5) * _sqrt(df * 3.141592653589793) * (u - 0.5)
    c = [0.0, 1.0] + [0.0]*9
    in_ = _div(1.0, df)
    c[2] = 0.16666666666666666 + 0.16666666666666666 * in_
    c[3] = (0.008333333333333333 * in_ + 0.06666666666666667) * in_ + 0.058333333333333334
    c[4] = ((0.0001984126984126984 * in_ + 0.0017857142857142857) * in_ + 0.026785714285714284) * in_ + 0.0251984126984127
    c[5] = (((2.7557319223985893e-06 * in_ + 0.0003747795414462081) * in_ - 0.0011078042328042327) * in_ + 0.010559964726631394) * in_ + 0.012039792768959435
    c[6] = ((((2.505210838544172e-08 * in_ - 6.270542728876062e-05) * in_ + 0.0005945867404200738) * in_ - 0.0016095979637646305) * in_ + 0.00610392115600449) * in_ + 0.003837005972422639
    c[7] = (((((1.6059043836821613e-10 * in_ + 1.54012654012654e-05) * in_ - 0.00016376804137220805) * in_ + 0.0006908420797309686) * in_ - 0.0012579159844784845) * in_ + 0.0010898206731540065) * in_ + 0.0032177478835464946
    c[8] = ((((((7.647163731819816e-13 * in_ - 3.9851014346715405e-06) * in_ + 4.9255746366361444e-05) * in_ - 0.000249472580470431) * in_ + 0.0006451304695145635) * in_ - 0.0007624513544032393) * in_ + 3.353097688001788e-05) * in_ + 0.001743826229834001
    c[9] = (((((((2.8114572543455206e-15 * in_ + 1.0914179173496788e-06) * in_ - 1.5303004486655377e-05) * in_ + 9.086710793521991e-05) * in_ - 0.00029133414466938067) * in_ + 0.0005140660578834113) * in_ - 0.00036307660358786886) * in_ - 0.0003110108632631878) * in_ + 0.0009647274732138864
    c[10] = ((((((((8.22063524662433e-18 * in_ - 3.123956959982987e-07) * in_ + 4.890304529197534e-06) * in_ - 3.3202652391372056e-05) * in_ + 0.00012645437628698076) * in_ - 0.00028690924218514614) * in_ + 0.00035764655430568635) * in_ - 0.00010230378073700413) * in_ - 0.0003694266780000966) * in_ + 0.0005422926281312969
    return evaluate_odd_polynomial(c, v)
def inverse_students_t(df, u, v, pexact):
    invert = False
    result = 0.0
    if pexact is not None:
        pexact[0][pexact[1]] = False
    if u > v:
        u, v = v, u
        invert = True
    if _floor(df) == df and df < 20.0:
        tolerance = _ldexp(1.0, 35)
        _t1 = itrunc(df)
        while True:
            if _t1 == 1:
                if u == 0.5:
                    result = 0.0
                else:
                    result = _div(-_cos(3.141592653589793 * u), _sin(3.141592653589793 * u))
                if pexact is not None:
                    pexact[0][pexact[1]] = True
            elif _t1 == 2:
                result = _div(2.0 * u - 1.0, _sqrt(2.0 * u * v))
                if pexact is not None:
                    pexact[0][pexact[1]] = True
            elif _t1 == 4:
                alpha = 4.0 * u * v
                root_alpha = _sqrt(alpha)
                r = _div(4.0 * _cos(_acos(root_alpha)/3.0), root_alpha)
                x = _sqrt(r - 4.0)
                result = -x if u - 0.5 < 0.0 else x
                if pexact is not None:
                    pexact[0][pexact[1]] = True
            elif _t1 == 6:
                if u < 1e-150:
                    return float(-1 if invert else 1) * inverse_students_t_hill(df, u)
                a = 4.0 * (u - u * u)
                b = cbrt(a)
                p = 6.0 * (1.0 + 0.8549879733383485 * (_div(1.0, b) - 1.0))
                p0 = 0.0
                while True:
                    p2 = p * p
                    p4 = p2 * p2
                    p5 = p * p4
                    p0 = p
                    p = _div(2.0 * (8.0 * a * p5 - 270.0 * p2 + 2187.0), 5.0 * (4.0 * a * p4 - 216.0 * p - 243.0))
                    if not abs(_div(p - p0, p)) > tolerance: break
                p = _sqrt(p - df)
                result = -p if u - 0.5 < 0.0 else p
            else:
                if df > 268435456.0:
                    result = -erfc_inv(2.0 * u) * 1.4142135623730951
                    if pexact is not None and df >= 1e+20:
                        pexact[0][pexact[1]] = True
                elif df < 3.0:
                    crossover = 0.2741999924182892 - df * 0.024214299395680428
                    if u > crossover:
                        result = inverse_students_t_body_series(df, u)
                    else:
                        result = inverse_students_t_tail_series(df, u)
                else:
                    u_exp = [0]
                    m_exp = _frexp(u, (u_exp, 0))
                    if m_exp > 0.0 and float(u_exp[0]) < df/0.6539999842643738:
                        result = inverse_students_t_hill(df, u)
                    else:
                        result = inverse_students_t_tail_series(df, u)
                break
            break
    else:
        if df > 268435456.0:
            result = -erfc_inv(2.0 * u) * 1.4142135623730951
            if pexact is not None and df >= 1e+20:
                pexact[0][pexact[1]] = True
        elif df < 3.0:
            crossover = 0.2741999924182892 - df * 0.024214299395680428
            if u > crossover:
                result = inverse_students_t_body_series(df, u)
            else:
                result = inverse_students_t_tail_series(df, u)
        else:
            u_exp = [0]
            m_exp = _frexp(u, (u_exp, 0))
            if m_exp > 0.0 and float(u_exp[0]) < df/0.6539999842643738:
                result = inverse_students_t_hill(df, u)
            else:
                result = inverse_students_t_tail_series(df, u)
    return -result if invert else result
def find_ibeta_inv_from_t_dist(a, p, _a, py):
    u = p/2.0
    v = 1.0 - u
    df = a * 2.0
    t = inverse_students_t(df, u, v, None)
    py[0][py[1]] = _div(t * t, df + t * t)
    return _div(df, df + t * t)
def fast_students_t_quantile_imp(df, p):
    probability = 1.0 - p if p > 0.5 else p
    t = 0.0
    x = 0.0
    y = [0.0]
    x = ibeta_inv(df/2.0, 0.5, 2.0 * probability, (y, 0))
    if df * y[0] > 1.7976931348623157e+308 * x:
        t = _raise_overflow_error('boost::math::students_t_quantile<%1%>(%1%,%1%)', None)
    else:
        t = _sqrt(_div(df * y[0], x))
    if p < 0.5:
        t = -t
    return t
def fast_students_t_quantile_imp_2(df, p):
    invert = False
    if df < 2.0 and _floor(df) != df:
        return fast_students_t_quantile_imp(df, p)
    if p > 0.5:
        p = 1.0 - p
        invert = True
    exact = [False]
    t = inverse_students_t(df, p, 1.0 - p, (exact, 0))
    if t == 0.0 or exact[0]:
        return -t if invert else t
    for i in range(3):
        t2 = t * t
        xb = _div(df, df + t2)
        y = _div(t2, df + t2)
        a = df/2.0
        if xb == 0.0:
            return -t if invert else t
        f1 = [0.0]
        f0 = ibeta_imp(a, 0.5, xb, False, True, (f1, 0)) if xb < y else ibeta_imp(0.5, a, y, True, True, (f1, 0))
        p0 = f0/2.0 - p
        rxb = _sqrt(xb)
        p1 = f1[0] * _sqrt(_div(y, df))
        p1 *= rxb
        p1 *= rxb
        p1 *= rxb
        if p1 < 2.2250738585072014e-308:
            return -t if invert else t
        p2 = _div(t * (df + 1.0), t * t + df)
        step = _div(p0, p1 + (p0 * p2)/2.0)
        t -= step
        if abs(step) < 1.0000000116860974e-07 * abs(t):
            break
    return -t if invert else t
def fast_students_t_quantile(df, p):
    return checked_narrowing_cast(fast_students_t_quantile_imp_2(df, p), 'boost::math::students_t_quantile<%1%>(%1%,%1%,%1%)')

# names of other modules; imported last because the modules refer to each other
from ...policies.error_handling import checked_narrowing_cast
from ...special_functions.beta import ibeta_imp
from ...special_functions.cbrt import cbrt
from ...special_functions.detail.erf_inv import erfc_inv
from ...special_functions.detail.ibeta_inverse import ibeta_inv
from ...special_functions.expm1 import expm1
from ...special_functions.gamma import tgamma_delta_ratio
from ...special_functions.trunc import itrunc
from ...tools.rational import evaluate_odd_polynomial, evaluate_polynomial_5
