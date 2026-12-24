"""Translated from specfunc/synchrotron.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _nan, _pow, _sqrt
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
synchrotron1_data = [30.364682982501076, 17.079395277408395, 4.560132133545073, 0.54928124673042, 0.03729760750693012, 0.0016136243020104125, 4.81916772120371e-05, 1.0512425288938e-06, 1.7463850467e-08, 2.2815486544e-10, 2.40443082e-12, 2.086588e-14, 1.5167e-16]
synchrotron1_cs = cheb_series_struct((synchrotron1_data, 0), 12, -1.0, 1.0, 9)
synchrotron2_data = [0.4490721623532661, 0.08983536779941872, 0.00810445737721513, 0.0004261716991089162, 1.47609631270746e-05, 3.6286336153e-07, 6.6634807498e-09, 9.49077166e-11, 1.079125e-12, 1.0022e-14, 7.7e-17, 5e-19]
synchrotron2_cs = cheb_series_struct((synchrotron2_data, 0), 11, -1.0, 1.0, 7)
synchrotron1a_data = [2.1329305161355, 0.07413528649542002, 0.00869680999099642, 0.0011703826248775692, 0.0001645105798619192, 2.4020102142064e-05, 3.5827756389389e-06, 5.447747626984e-07, 8.38802856196e-08, 1.3069882684e-08, 2.053099071e-09, 3.25187537e-10, 5.17914041e-11, 8.3002988e-12, 1.3352728e-12, 2.15915e-13, 3.49967e-14, 5.6994e-15, 9.291e-16, 1.52e-16, 2.49e-17, 4.1e-18, 7e-19]
synchrotron1a_cs = cheb_series_struct((synchrotron1a_data, 0), 22, -1.0, 1.0, 11)
synchrotron21_data = [38.617839923843086, 23.037715594963736, 5.3802499868335705, 0.6156793806995711, 0.04066880046688956, 0.0017296274552648413, 5.1061258836577e-05, 1.10459595022e-06, 1.8235530206e-08, 2.370769803e-10, 2.4887296e-12, 2.1529e-14, 1.56e-16]
synchrotron21_cs = cheb_series_struct((synchrotron21_data, 0), 12, -1.0, 1.0, 9)
synchrotron22_data = [7.906314827066081, 3.1353463612853427, 0.48548794774537146, 0.03948166758272372, 0.00196616223348088, 6.59078932293042e-05, 1.5857561349856e-06, 2.86865301123e-08, 4.04120236e-10, 4.5568444e-12, 4.20459e-14, 3.232e-16, 2.1e-18]
synchrotron22_cs = cheb_series_struct((synchrotron22_data, 0), 12, -1.0, 1.0, 8)
synchrotron2a_data = [2.0203370941707135, 0.010956237121807403, 0.0008542384730114676, 7.23430242132822e-05, 6.3124427962699e-06, 5.648193141174e-07, 5.12832480138e-08, 4.7196532914e-09, 4.380744214e-10, 4.10268149e-11, 3.8623072e-12, 3.661323e-13, 3.48023e-14, 3.3301e-15, 3.19e-16, 3.07e-17, 3e-18]
synchrotron2a_cs = cheb_series_struct((synchrotron2a_data, 0), 16, -1.0, 1.0, 8)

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

def gsl_sf_synchrotron_1_e(x, result):
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        z = _pow(x, 0.3333333333333333)
        cf = 1.0 - 0.843812762813205 * z * z
        result.val = 2.1495282415344787 * z * cf
        result.err = 2.220446049250313e-16 * result.val
        return 0
    elif x <= 4.0:
        c0 = 1.8137993642342178
        px = _pow(x, 0.3333333333333333)
        px11 = gsl_sf_pow_int(px, 11)
        t = x * x / 8.0 - 1.0
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_e(synchrotron1_cs, t, result_c1)
        cheb_eval_e(synchrotron2_cs, t, result_c2)
        result.val = px * result_c1.val - px11 * result_c2.val - c0 * x
        result.err = px * result_c1.err + px11 * result_c2.err + c0 * x * 2.220446049250313e-16
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 809.5959068940161:
        c0 = 0.22579135264472744
        t = _fdiv(12.0 - x, x + 4.0)
        result_c1 = gsl_sf_result_struct()
        cheb_eval_e(synchrotron1a_cs, t, result_c1)
        result.val = _sqrt(x) * result_c1.val * _exp(c0 - x)
        result.err = 4.440892098500626e-16 * result.val * (abs(c0 - x) + 1.0)
        return 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_synchrotron_2_e(x, result):
    if x < 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < 4.2146848510894035e-08:
        z = _pow(x, 0.3333333333333333)
        cf = 1.0 - 1.17767156510235 * z * x
        result.val = 1.0747641207672394 * z * cf
        result.err = 4.440892098500626e-16 * result.val
        return 0
    elif x <= 4.0:
        px = _pow(x, 0.3333333333333333)
        px5 = gsl_sf_pow_int(px, 5)
        t = x * x / 8.0 - 1.0
        cheb1 = gsl_sf_result_struct()
        cheb2 = gsl_sf_result_struct()
        cheb_eval_e(synchrotron21_cs, t, cheb1)
        cheb_eval_e(synchrotron22_cs, t, cheb2)
        result.val = px * cheb1.val - px5 * cheb2.val
        result.err = px * cheb1.err + px5 * cheb2.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    elif x < 809.5959068940161:
        c0 = 0.22579135264472744
        t = _fdiv(10.0 - x, x + 2.0)
        cheb1 = gsl_sf_result_struct()
        cheb_eval_e(synchrotron2a_cs, t, cheb1)
        result.val = _sqrt(x) * _exp(c0 - x) * cheb1.val
        result.err = 2.220446049250313e-16 * result.val * (abs(c0 - x) + 1.0)
        return 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_synchrotron_1(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_synchrotron_1_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_synchrotron_1_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_synchrotron_2(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_synchrotron_2_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_synchrotron_2_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.pow_int import gsl_sf_pow_int
