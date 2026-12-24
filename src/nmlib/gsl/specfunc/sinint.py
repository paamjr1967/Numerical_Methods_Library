"""Translated from specfunc/sinint.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _cos, _fdiv, _log, _nan, _sin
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
f1_data = [-0.11910819690513635, -0.024782314499623623, 0.001191028145335782, -9.27027714388562e-05, 9.3373141568271e-06, -1.1058287820557e-06, 1.46477207146e-07, -2.10694496288e-08, 3.2293492367e-09, -5.206529618e-10, 8.74878885e-11, -1.52176187e-11, 2.7257192e-12, -5.007053e-13, 9.40241e-14, -1.80014e-14, 3.5063e-15, -6.935e-16, 1.391e-16, -2.82e-17]
f1_cs = cheb_series_struct((f1_data, 0), 19, -1.0, 1.0, 10)
f2_data = [-0.03484092538970132, -0.01668422056779597, 0.0006752901241237738, -5.35066622544701e-05, 6.2693421779007e-06, -9.526638801991e-07, 1.745629224251e-07, -3.68795403065e-08, 8.7202677705e-09, -2.2601970392e-09, 6.324624977e-10, -1.888911889e-10, 5.96774674e-11, -1.98044313e-11, 6.8641396e-12, -2.473102e-12, 9.22636e-13, -3.552364e-13, 1.407606e-13, -5.72623e-14, 2.38654e-14, -1.01714e-14, 4.4259e-15, -1.9634e-15, 8.868e-16, -4.074e-16, 1.901e-16, -9e-17, 4.32e-17]
f2_cs = cheb_series_struct((f2_data, 0), 28, -1.0, 1.0, 14)
g1_data = [-0.3040578798253496, -0.05668909845971206, 0.0039046158173275643, -0.0003746075959202261, 4.35431556559844e-05, -5.7417294453025e-06, 8.282552104503e-07, -1.278245892595e-07, 2.07978352949e-08, -3.5313205922e-09, 6.210824236e-10, -1.125215474e-10, 2.09088918e-11, -3.9715832e-12, 7.690431e-13, -1.514697e-13, 3.02892e-14, -6.14e-15, 1.2601e-15, -2.615e-16, 5.48e-17]
g1_cs = cheb_series_struct((g1_data, 0), 20, -1.0, 1.0, 13)
g2_data = [-0.09673293675324322, -0.04520779079574599, 0.0028190005352706523, -0.000289916774075916, 4.07444664601121e-05, -7.1056382192354e-06, 1.4534723163019e-06, -3.364116512503e-07, 8.59774367886e-08, -2.38437656302e-08, 7.083190634e-09, -2.2318068154e-09, 7.401087359e-10, -2.567171162e-10, 9.26707021e-11, -3.46693311e-11, 1.33950573e-11, -5.3290754e-12, 2.1775312e-12, -9.118621e-13, 3.905864e-13, -1.708459e-13, 7.62015e-14, -3.46151e-14, 1.59996e-14, -7.5213e-15, 3.597e-15, -1.753e-15, 8.738e-16, -4.487e-16, 2.397e-16, -1.347e-16, 8.01e-17, -5.01e-17]
g2_cs = cheb_series_struct((g2_data, 0), 33, -1.0, 1.0, 20)
si_data = [-0.1315646598184842, -0.2776578526973602, 0.03544140548666592, -0.002563163144793398, 0.0001162365390497009, -3.5904327241606e-06, 8.02342123706e-08, -1.3562997693e-09, 1.79440722e-11, -1.908387e-13, 1.667e-15, -1.22e-17]
si_cs = cheb_series_struct((si_data, 0), 11, -1.0, 1.0, 9)
ci_data = [-0.34004281856055363, -1.0330216640117746, 0.19388222659917081, -0.019182604360198658, 0.0011078925258478497, -4.157234558247209e-05, 1.09278524300229e-06, -2.123285954183e-08, 3.1733482164e-10, -3.76141548e-12, 3.622653e-14, -2.8912e-16, 1.94e-18]
ci_cs = cheb_series_struct((ci_data, 0), 12, -1.0, 1.0, 9)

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

def fg_asymp(x, f, g):
    xbig = 67108864.0
    xmaxf = 4.49423283715579e+307
    xmaxg = 6.703903964971299e+153
    xbnd = 7.07106781187
    x2 = x * x
    if x <= xbnd:
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_e(f1_cs, ((1.0 / x2 if x2 else _fdiv(1.0, x2)) - 0.04125) / 0.02125, result_c1)
        cheb_eval_e(g1_cs, ((1.0 / x2 if x2 else _fdiv(1.0, x2)) - 0.04125) / 0.02125, result_c2)
        f.val = (1.0 + result_c1.val) / x if x else _fdiv(1.0 + result_c1.val, x)
        g.val = (1.0 + result_c2.val) / x2 if x2 else _fdiv(1.0 + result_c2.val, x2)
        f.err = (result_c1.err / x if x else _fdiv(result_c1.err, x)) + 4.440892098500626e-16 * abs(f.val)
        g.err = (result_c2.err / x2 if x2 else _fdiv(result_c2.err, x2)) + 4.440892098500626e-16 * abs(g.val)
    elif x <= xbig:
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_e(f2_cs, (100.0 / x2 if x2 else _fdiv(100.0, x2)) - 1.0, result_c1)
        cheb_eval_e(g2_cs, (100.0 / x2 if x2 else _fdiv(100.0, x2)) - 1.0, result_c2)
        f.val = (1.0 + result_c1.val) / x if x else _fdiv(1.0 + result_c1.val, x)
        g.val = (1.0 + result_c2.val) / x2 if x2 else _fdiv(1.0 + result_c2.val, x2)
        f.err = (result_c1.err / x if x else _fdiv(result_c1.err, x)) + 4.440892098500626e-16 * abs(f.val)
        g.err = (result_c2.err / x2 if x2 else _fdiv(result_c2.err, x2)) + 4.440892098500626e-16 * abs(g.val)
    else:
        f.val = (1.0 / x if x else _fdiv(1.0, x)) if x < xmaxf else 0.0
        g.val = (1.0 / x2 if x2 else _fdiv(1.0, x2)) if x < xmaxg else 0.0
        f.err = 4.440892098500626e-16 * abs(f.val)
        g.err = 4.440892098500626e-16 * abs(g.val)
    return

def gsl_sf_Si_e(x, result):
    ax = abs(x)
    if ax < 1.4901161193847656e-08:
        result.val = x
        result.err = 0.0
        return 0
    elif ax <= 4.0:
        result_c = gsl_sf_result_struct()
        cheb_eval_e(si_cs, (x * x - 8.0) * 0.125, result_c)
        result.val = x * (0.75 + result_c.val)
        result.err = ax * result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        f = gsl_sf_result_struct()
        g = gsl_sf_result_struct()
        fg_asymp(ax, f, g)
        result.val = 1.5707963267948966 - f.val * _cos(ax) - g.val * _sin(ax)
        result.err = f.err + g.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        if x < 0.0:
            result.val = -result.val
        return 0

def gsl_sf_Ci_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x <= 4.0:
        lx = _log(x)
        y = (x * x - 8.0) * 0.125
        result_c = gsl_sf_result_struct()
        cheb_eval_e(ci_cs, y, result_c)
        result.val = lx - 0.5 + result_c.val
        result.err = 4.440892098500626e-16 * (abs(lx) + 0.5) + result_c.err
        result.err += 4.440892098500626e-16 * abs(result.val)
        return 0
    else:
        sin_result = gsl_sf_result_struct()
        cos_result = gsl_sf_result_struct()
        stat_sin = gsl_sf_sin_e(x, sin_result)
        stat_cos = gsl_sf_cos_e(x, cos_result)
        f = gsl_sf_result_struct()
        g = gsl_sf_result_struct()
        fg_asymp(x, f, g)
        result.val = f.val * sin_result.val - g.val * cos_result.val
        result.err = abs(f.err * sin_result.val)
        result.err += abs(g.err * cos_result.val)
        result.err += abs(f.val * sin_result.err)
        result.err += abs(g.val * cos_result.err)
        result.err += 4.440892098500626e-16 * abs(result.val)
        return stat_sin if stat_sin != 0 else stat_cos if stat_cos != 0 else 0

def gsl_sf_Si(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_Si_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_Si_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_Ci(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_Ci_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_Ci_e(x, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.trig_.sin_cos import gsl_sf_cos_e, gsl_sf_sin_e
