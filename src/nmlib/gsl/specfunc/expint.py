"""Translated from specfunc/expint.c of the GNU Scientific Library 2.9.
Copyright (C) 2007 Brian Gough
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001, 2002 Gerard Jungman
Author: G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _inf, _log, _nan, _pow
from .._types import gsl_sf_result_struct

class cheb_series_struct(_Struct):
    __slots__ = ('c', 'order', 'a', 'b', 'order_sp')

    def __init__(self, c=None, order=0, a=0.0, b=0.0, order_sp=0):
        self.c = c
        self.order = order
        self.a = a
        self.b = b
        self.order_sp = order_sp

    def copy(self):
        return cheb_series_struct(self.c, self.order, self.a, self.b, self.order_sp)
AE11_data = [0.12150323971606579, -0.06508877851355015, 0.00489765135745967, -0.000649237843027216, 9.3840434587471e-05, 4.20236380882e-07, -8.113374735904e-06, 2.804247688663e-06, 5.6487164441e-08, -3.4480917445e-07, 5.8209273578e-08, 3.8711426349e-08, -1.2453235014e-08, -5.118504888e-09, 2.148771527e-09, 8.68459898e-10, -3.43650105e-10, -1.79796603e-10, 4.744206e-11, 4.0423282e-11, -3.543928e-12, -8.853444e-12, -9.60151e-13, 1.692921e-12, 6.0799e-13, -2.24338e-13, -2.00327e-13, -6.246e-15, 4.5571e-14, 1.6383e-14, -5.561e-15, -6.074e-15, -8.62e-16, 1.223e-15, 7.16e-16, -2.4e-17, -2.01e-16, -8.2e-17, 1.7e-17]
AE11_cs = cheb_series_struct((AE11_data, 0), 38, -1.0, 1.0, 20)
AE12_data = [0.5824174951347267, -0.15834885090578274, -0.006764275590323141, 0.005125843950185725, 0.000435232492169391, -0.000143613366305483, -4.1801320556301e-05, -2.71339575864e-06, 1.151381913647e-06, 4.20650022012e-07, 6.6581901391e-08, 6.62143777e-10, -2.84410487e-09, -9.40724197e-10, -1.77476602e-10, -1.5830222e-11, 2.905732e-12, 1.769356e-12, 4.92735e-13, 9.3709e-14, 1.0707e-14, -5.37e-16, -7.16e-16, -2.44e-16, -5.8e-17]
AE12_cs = cheb_series_struct((AE12_data, 0), 24, -1.0, 1.0, 15)
E11_data = [-16.113461655571495, 7.79407277874268, -1.955405818863142, 0.37337293866277943, -0.05692503191092902, 0.0072110777696600915, -0.0007810490144984159, 7.388093356262168e-05, -6.2028618758082e-06, 4.6816002303176e-07, -3.209288853329e-08, 2.01519974874e-09, -1.1673686816e-10, 6.27627066e-12, -3.1481541e-13, 1.479904e-14, -6.5457e-16, 2.733e-17, -1.08e-18]
E11_cs = cheb_series_struct((E11_data, 0), 18, -1.0, 1.0, 13)
E12_data = [-0.037390214792202794, 0.042723986062209576, -0.13031820798497004, 0.01441912402469889, -0.0013461707805106802, 0.0001073102925306378, -7.42999951611943e-06, 4.5377325690753e-07, -2.47641721139e-08, 1.22076581374e-09, -5.48514148e-11, 2.26362142e-12, -8.635897e-14, 3.06291e-15, -1.0148e-16, 3.15e-18]
E12_cs = cheb_series_struct((E12_data, 0), 15, -1.0, 1.0, 10)
AE13_data = [-0.6057732466406035, -0.1125352434836609, 0.013432266247902778, -0.001926845187381145, 0.000309118337720603, -5.3564132129618e-05, 9.827812880247e-06, -1.885368984916e-06, 3.74943193568e-07, -7.682345587e-08, 1.6143270567e-08, -3.466802211e-09, 7.58754209e-10, -1.68864333e-10, 3.8145706e-11, -8.733026e-12, 2.023672e-12, -4.74132e-13, 1.12211e-13, -2.6804e-14, 6.457e-15, -1.568e-15, 3.83e-16, -9.4e-17, 2.3e-17]
AE13_cs = cheb_series_struct((AE13_data, 0), 24, -1.0, 1.0, 15)
AE14_data = [-0.1892918000753017, -0.08648117855259871, 0.00722410154374659, -0.00080975594575573, 0.00010999134432661, -1.717332998937e-05, 2.98562751447e-06, -5.6596491457e-07, 1.1526808397e-07, -2.49503044e-08, 5.6923242e-09, -1.35995766e-09, 3.3846628e-10, -8.737853e-11, 2.331588e-11, -6.41148e-12, 1.81224e-12, -5.2538e-13, 1.5592e-13, -4.729e-14, 1.463e-14, -4.61e-15, 1.48e-15, -4.8e-16, 1.6e-16, -5e-17]
AE14_cs = cheb_series_struct((AE14_data, 0), 25, -1.0, 1.0, 13)

def cheb_eval_e(cs, x, result):
    d = 0.0
    dd = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    e = 0.0
    for j in range(cs.order, 1 - 1, -1):
        temp = d
        d = y2 * d - dd + cs.c[0][cs.c[1] + j]
        e += abs(y2 * temp) + abs(dd) + abs(cs.c[0][cs.c[1] + j])
        dd = temp
    temp = d
    d = y * d - dd + 0.5 * cs.c[0][cs.c[1]]
    e += abs(y * temp) + abs(dd) + 0.5 * abs(cs.c[0][cs.c[1]])
    result.val = d
    result.err = 2.220446049250313e-16 * e + abs(cs.c[0][cs.c[1] + cs.order])
    return 0

def expint_E1_impl(x, result, scale):
    xmaxt = 708.3964185322641
    xmax = xmaxt - _log(xmaxt)
    if x < -xmax and (not scale):
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x <= -10.0:
        s = (1.0 / x if x else _fdiv(1.0, x)) * (1.0 if scale else _exp(-x))
        result_c = gsl_sf_result_struct()
        cheb_eval_e(AE11_cs, (20.0 / x if x else _fdiv(20.0, x)) + 1.0, result_c)
        result.val = s * (1.0 + result_c.val)
        result.err = s * result_c.err
        result.err += 4.440892098500626e-16 * (abs(x) + 1.0) * abs(result.val)
        return 0
    elif x <= -4.0:
        s = (1.0 / x if x else _fdiv(1.0, x)) * (1.0 if scale else _exp(-x))
        result_c = gsl_sf_result_struct()
        cheb_eval_e(AE12_cs, ((40.0 / x if x else _fdiv(40.0, x)) + 7.0) / 3.0, result_c)
        result.val = s * (1.0 + result_c.val)
        result.err = s * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x <= -1.0:
        ln_term = -_log(abs(x))
        scale_factor = _exp(x) if scale else 1.0
        result_c = gsl_sf_result_struct()
        cheb_eval_e(E11_cs, (2.0 * x + 5.0) / 3.0, result_c)
        result.val = scale_factor * (ln_term + result_c.val)
        result.err = scale_factor * (result_c.err + 2.220446049250313e-16 * abs(ln_term))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x == 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x <= 1.0:
        ln_term = -_log(abs(x))
        scale_factor = _exp(x) if scale else 1.0
        result_c = gsl_sf_result_struct()
        cheb_eval_e(E12_cs, x, result_c)
        result.val = scale_factor * (ln_term - 0.6875 + x + result_c.val)
        result.err = scale_factor * (result_c.err + 2.220446049250313e-16 * abs(ln_term))
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x <= 4.0:
        s = (1.0 / x if x else _fdiv(1.0, x)) * (1.0 if scale else _exp(-x))
        result_c = gsl_sf_result_struct()
        cheb_eval_e(AE13_cs, ((8.0 / x if x else _fdiv(8.0, x)) - 5.0) / 3.0, result_c)
        result.val = s * (1.0 + result_c.val)
        result.err = s * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x <= xmax or scale:
        s = (1.0 / x if x else _fdiv(1.0, x)) * (1.0 if scale else _exp(-x))
        result_c = gsl_sf_result_struct()
        cheb_eval_e(AE14_cs, (8.0 / x if x else _fdiv(8.0, x)) - 1.0, result_c)
        result.val = s * (1.0 + result_c.val)
        result.err = s * (2.220446049250313e-16 + result_c.err)
        result.err += 2.0 * (x + 1.0) * 2.220446049250313e-16 * abs(result.val)
        if result.val == 0.0:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            gsl_error('underflow', 15)
            return 15
        else:
            return 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def expint_E2_impl(x, result, scale):
    xmaxt = 708.3964185322641
    xmax = xmaxt - _log(xmaxt)
    if x < -xmax and (not scale):
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif x == 0.0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif x < 100.0:
        ex = 1.0 if scale else _exp(-x)
        result_E1 = gsl_sf_result_struct()
        stat_E1 = expint_E1_impl(x, result_E1, scale)
        result.val = ex - x * result_E1.val
        result.err = 2.220446049250313e-16 * ex + abs(x) * result_E1.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_E1
    elif x < xmax or scale:
        s = 1.0 if scale else _exp(-x)
        c1 = -2.0
        c2 = 6.0
        c3 = -24.0
        c4 = 120.0
        c5 = -720.0
        c6 = 5040.0
        c7 = -40320.0
        c8 = 362880.0
        c9 = -3628800.0
        c10 = 39916800.0
        c11 = -479001600.0
        c12 = 6227020800.0
        c13 = -87178291200.0
        y = 1.0 / x if x else _fdiv(1.0, x)
        sum6 = c6 + y * (c7 + y * (c8 + y * (c9 + y * (c10 + y * (c11 + y * (c12 + y * c13))))))
        sum = y * (c1 + y * (c2 + y * (c3 + y * (c4 + y * (c5 + y * sum6)))))
        result.val = s * (1.0 + sum) / x if x else _fdiv(s * (1.0 + sum), x)
        result.err = 2.0 * (x + 1.0) * 2.220446049250313e-16 * result.val
        if result.val == 0.0:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            gsl_error('underflow', 15)
            return 15
        else:
            return 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def expint_En_impl(n, x, result, scale):
    if n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        if x == 0.0:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        else:
            result.val = (1.0 if scale else _exp(-x)) / x if x else _fdiv(1.0 if scale else _exp(-x), x)
            result.err = 4.440892098500626e-16 * abs(result.val)
            if abs(result.val) < 2.2250738585072014e-308:
                gsl_error('underflow', 15)
                return 15
            return 0
    elif n == 1:
        return expint_E1_impl(x, result, scale)
    elif n == 2:
        return expint_E2_impl(x, result, scale)
    else:
        if x < 0.0:
            result.val = _nan
            result.err = _nan
            gsl_error('domain error', 1)
            return 1
        if x == 0.0:
            result.val = (_exp(x) if scale else 1.0) * _fdiv(1.0, n - 1.0)
            result.err = 4.440892098500626e-16 * abs(result.val)
            if abs(result.val) < 2.2250738585072014e-308:
                gsl_error('underflow', 15)
                return 15
            return 0
        else:
            result_g = gsl_sf_result_struct()
            prefactor = _pow(x, float(n - 1))
            status = gsl_sf_gamma_inc_e(float(1 - n), x, result_g)
            scale_factor = _exp(x) if scale else 1.0
            result.val = scale_factor * prefactor * result_g.val
            result.err = 4.440892098500626e-16 * abs(result.val)
            result.err += 2.0 * abs(scale_factor * prefactor * result_g.err)
            if status == 0:
                if abs(result.val) < 2.2250738585072014e-308:
                    gsl_error('underflow', 15)
                    return 15
            return status

def gsl_sf_expint_E1_e(x, result):
    return expint_E1_impl(x, result, 0)

def gsl_sf_expint_E1_scaled_e(x, result):
    return expint_E1_impl(x, result, 1)

def gsl_sf_expint_E2_e(x, result):
    return expint_E2_impl(x, result, 0)

def gsl_sf_expint_E2_scaled_e(x, result):
    return expint_E2_impl(x, result, 1)

def gsl_sf_expint_En_e(n, x, result):
    return expint_En_impl(n, x, result, 0)

def gsl_sf_expint_En_scaled_e(n, x, result):
    return expint_En_impl(n, x, result, 1)

def gsl_sf_expint_Ei_e(x, result):
    status = gsl_sf_expint_E1_e(-x, result)
    result.val = -result.val
    return status

def gsl_sf_expint_Ei_scaled_e(x, result):
    status = gsl_sf_expint_E1_scaled_e(-x, result)
    result.val = -result.val
    return status

def gsl_sf_expint_E1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_E1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_E1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_E1_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_E1_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_E1_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_E2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_E2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_E2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_E2_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_E2_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_E2_scaled_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_En(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_En_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_En_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_En_scaled(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_En_scaled_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_En_scaled_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_Ei(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_Ei_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_Ei_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_expint_Ei_scaled(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_expint_Ei_scaled_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_expint_Ei_scaled_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.gamma_.gamma_inc import gsl_sf_gamma_inc_e
