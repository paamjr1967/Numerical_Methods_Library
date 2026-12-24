"""Translated from specfunc/transport.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _int, _log, _nan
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
transport2_data = [1.6717604464345386, -0.1477353599467945, 0.014821381994693635, -0.0014195330326305614, 0.0001306541324415708, -1.17155795867579e-05, 1.0333498445756e-06, -9.01911304223e-08, 7.8177169833e-09, -6.744565684e-10, 5.79946394e-11, -4.9747619e-12, 4.25961e-13, -3.6422e-14, 3.111e-15, -2.65e-16, 2.3e-17, -1.9e-18]
transport2_cs = cheb_series_struct((transport2_data, 0), 17, -1.0, 1.0, 9)
transport3_data = [0.762012543243872, -0.10567438770505853, 0.011977808481965781, -0.0012144015203698307, 0.0001155099769392855, -1.05815992124423e-05, 9.474663385302e-07, -8.36221212858e-08, 7.3109099278e-09, -6.350594779e-10, 5.49118282e-11, -4.7321395e-12, 4.067695e-13, -3.48971e-14, 2.9892e-15, -2.56e-16, 2.19e-17, -1.9e-18]
transport3_cs = cheb_series_struct((transport3_data, 0), 17, -1.0, 1.0, 9)
transport4_data = [0.4807570994615111, -0.08175378810321084, 0.01002700665975163, -0.001059933935982015, 0.0001034506245030405, -9.6442705485899e-06, 8.745544408515e-07, -7.79321207981e-08, 6.8649886141e-09, -5.999571076e-10, 5.21366241e-11, -4.5118382e-12, 3.892159e-13, -3.34936e-14, 2.8767e-15, -2.467e-16, 2.11e-17, -1.8e-18]
transport4_cs = cheb_series_struct((transport4_data, 0), 17, -1.0, 1.0, 9)
transport5_data = [0.3477777771339108, -0.06645698897605043, 0.008611072656883309, -0.0009396682223755538, 9.36324806081513e-05, -8.8571319340833e-06, 8.11914989145e-07, -7.2957654233e-08, 6.46971455e-09, -5.68490283e-10, 4.9625598e-11, -4.31094e-12, 3.731e-13, -3.2198e-14, 2.772e-15, -2.38e-16, 2.1e-17, -1.8e-18]
transport5_cs = cheb_series_struct((transport5_data, 0), 17, -1.0, 1.0, 9)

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

def transport_sumexp(numexp, order, t, x):
    rk = float(numexp)
    sumexp = 0.0
    for k in range(1, numexp + 1):
        sum2 = 1.0
        xk = _fdiv(1.0, rk * x)
        xk1 = 1.0
        for j in range(1, order + 1):
            sum2 = sum2 * xk1 * xk + 1.0
            xk1 += 1.0
        sumexp *= t
        sumexp += sum2
        rk -= 1.0
    return sumexp

def gsl_sf_transport_2_e(x, result):
    val_infinity = 3.289868133696453
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.470348358154297e-08:
        result.val = x
        result.err = 2.220446049250313e-16 * abs(x) + x * x / 2.0
        return 0
    elif x <= 4.0:
        t = x * x / 8.0 - 0.5 - 0.5
        result_c = gsl_sf_result_struct()
        cheb_eval_e(transport2_cs, t, result_c)
        result.val = x * result_c.val
        result.err = x * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 36.04365338911715:
        numexp = _int(36.04365338911715 / x if x else _fdiv(36.04365338911715, x)) + 1
        sumexp = transport_sumexp(numexp, 2, _exp(-x), x)
        t = 2.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + abs(t) * et)
        return 0
    elif x < 9007199254740992.0:
        numexp = 1
        sumexp = transport_sumexp(numexp, 2, 1.0, x)
        t = 2.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0
    else:
        t = 2.0 * _log(x) - x
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0

def gsl_sf_transport_3_e(x, result):
    val_infinity = 7.212341418957566
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x < 4.470348358154297e-08:
        result.val = 0.5 * x * x
        result.err = 4.440892098500626e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0
    elif x <= 4.0:
        x2 = x * x
        t = x2 / 8.0 - 0.5 - 0.5
        result_c = gsl_sf_result_struct()
        cheb_eval_e(transport3_cs, t, result_c)
        result.val = x2 * result_c.val
        result.err = x2 * result_c.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 36.04365338911715:
        numexp = _int(36.04365338911715 / x if x else _fdiv(36.04365338911715, x)) + 1
        sumexp = transport_sumexp(numexp, 3, _exp(-x), x)
        t = 3.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + abs(t) * et)
        return 0
    elif x < 1.3510798882111488e+16:
        numexp = 1
        sumexp = transport_sumexp(numexp, 3, 1.0, x)
        t = 3.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0
    else:
        t = 3.0 * _log(x) - x
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0

def gsl_sf_transport_4_e(x, result):
    val_infinity = 25.975757609067315
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x < 4.470348358154297e-08:
        result.val = x * x * x / 3.0
        result.err = 6.661338147750939e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0
    elif x <= 4.0:
        x2 = x * x
        t = x2 / 8.0 - 0.5 - 0.5
        result_c = gsl_sf_result_struct()
        cheb_eval_e(transport4_cs, t, result_c)
        result.val = x2 * x * result_c.val
        result.err = x2 * x * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 36.04365338911715:
        numexp = _int(36.04365338911715 / x if x else _fdiv(36.04365338911715, x)) + 1
        sumexp = transport_sumexp(numexp, 4, _exp(-x), x)
        t = 4.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0
    elif x < 1.3510798882111488e+16:
        numexp = 1
        sumexp = transport_sumexp(numexp, 4, 1.0, x)
        t = 4.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0
    else:
        t = 4.0 * _log(x) - x
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0

def gsl_sf_transport_5_e(x, result):
    val_infinity = 124.4313306172044
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif x < 4.470348358154297e-08:
        result.val = x * x * x * x / 4.0
        result.err = 8.881784197001252e-16 * result.val
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return 0
    elif x <= 4.0:
        x2 = x * x
        t = x2 / 8.0 - 0.5 - 0.5
        result_c = gsl_sf_result_struct()
        cheb_eval_e(transport5_cs, t, result_c)
        result.val = x2 * x2 * result_c.val
        result.err = x2 * x2 * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 36.04365338911715:
        numexp = _int(36.04365338911715 / x if x else _fdiv(36.04365338911715, x)) + 1
        sumexp = transport_sumexp(numexp, 5, _exp(-x), x)
        t = 5.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0
    elif x < 1.3510798882111488e+16:
        numexp = 1
        sumexp = transport_sumexp(numexp, 5, 1.0, x)
        t = 5.0 * _log(x) - x + _log(sumexp)
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0
    else:
        t = 5.0 * _log(x) - x
        if t < -36.04365338911715:
            result.val = val_infinity
            result.err = 4.440892098500626e-16 * val_infinity
        else:
            et = _exp(t)
            result.val = val_infinity - et
            result.err = 4.440892098500626e-16 * (val_infinity + (abs(t) + 1.0) * et)
        return 0

def gsl_sf_transport_2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_transport_2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_transport_2_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_transport_3(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_transport_3_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_transport_3_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_transport_4(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_transport_4_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_transport_4_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_transport_5(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_transport_5_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_transport_5_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
