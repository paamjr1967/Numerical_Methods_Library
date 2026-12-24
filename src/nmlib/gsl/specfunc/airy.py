"""Translated from specfunc/airy.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _exp, _fdiv, _inf, _sqrt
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
am21_data = [0.0065809191761485, 0.0023675984685722, 0.0001324741670371, 1.57600904043e-05, 2.7529702663e-06, 6.102679017e-07, 1.595088468e-07, 4.71033947e-08, 1.52933871e-08, 5.3590722e-09, 2.000091e-09, 7.872292e-10, 3.243103e-10, 1.390106e-10, 6.17011e-11, 2.82491e-11, 1.32979e-11, 6.4188e-12, 3.1697e-12, 1.5981e-12, 8.213e-13, 4.296e-13, 2.284e-13, 1.232e-13, 6.75e-14, 3.74e-14, 2.1e-14, 1.19e-14, 6.8e-15, 3.9e-15, 2.3e-15, 1.3e-15, 8e-16, 5e-16, 3e-16, 1e-16, 1e-16]
am21_cs = cheb_series_struct((am21_data, 0), 36, -1.0, 1.0, 20)
ath1_data = [-0.07125837815669366, -0.00590471979831451, -0.00012114544069499, -9.8860854227e-06, -1.38084097352e-06, -2.6142640172e-07, -6.050432589e-08, -1.618436223e-08, -4.83464911e-09, -1.57655272e-09, -5.5231518e-10, -2.0545441e-10, -8.043412e-11, -3.291252e-11, -1.399875e-11, -6.16151e-12, -2.79614e-12, -1.30428e-12, -6.2373e-13, -3.0512e-13, -1.5239e-13, -7.758e-14, -4.02e-14, -2.117e-14, -1.132e-14, -6.14e-15, -3.37e-15, -1.88e-15, -1.05e-15, -6e-16, -3.4e-16, -2e-16, -1.1e-16, -7e-17, -4e-17, -2e-17]
ath1_cs = cheb_series_struct((ath1_data, 0), 35, -1.0, 1.0, 15)
am22_data = [-0.01562844480625341, 0.00778336445239681, 0.00086705777047718, 0.00015696627315611, 3.563962571432e-05, 9.24598335425e-06, 2.6211016185e-06, 7.9188221651e-07, 2.5104152792e-07, 8.265223206e-08, 2.805711662e-08, 9.7682109e-09, 3.47407923e-09, 1.25828132e-09, 4.6298826e-10, 1.7272825e-10, 6.523192e-11, 2.490471e-11, 9.60156e-12, 3.73448e-12, 1.46417e-12, 5.7826e-13, 2.2991e-13, 9.197e-14, 3.7e-14, 1.496e-14, 6.08e-15, 2.48e-15, 1.01e-15, 4.1e-16, 1.7e-16, 7e-17, 2e-17]
am22_cs = cheb_series_struct((am22_data, 0), 32, -1.0, 1.0, 15)
ath2_data = [0.00440527345871877, -0.03042919452318455, -0.00138565328377179, -0.00018044439089549, -3.380847108327e-05, -7.67818353522e-06, -1.96783944371e-06, -5.4837271158e-07, -1.6254615505e-07, -5.053049981e-08, -1.631580701e-08, -5.43420411e-09, -1.85739855e-09, -6.489512e-10, -2.3105948e-10, -8.363282e-11, -3.071196e-11, -1.142367e-11, -4.29811e-12, -1.63389e-12, -6.2693e-13, -2.426e-13, -9.461e-14, -3.716e-14, -1.469e-14, -5.84e-15, -2.33e-15, -9.3e-16, -3.7e-16, -1.5e-16, -6e-17, -2e-17]
ath2_cs = cheb_series_struct((ath2_data, 0), 31, -1.0, 1.0, 16)
ai_data_f = [-0.03797135849667, 0.05919188853726364, 0.0009862928057727998, 6.84884381907656e-06, 2.594202596219e-08, 6.176612774e-11, 1.0092454e-13, 1.2014e-16, 1e-19]
aif_cs = cheb_series_struct((ai_data_f, 0), 8, -1.0, 1.0, 8)
ai_data_g = [0.01815236558116127, 0.02157256316601076, 0.00025678356987483, 1.42652141197e-06, 4.57211492e-09, 9.52517e-12, 1.392e-14, 1e-17]
aig_cs = cheb_series_struct((ai_data_g, 0), 7, -1.0, 1.0, 7)
data_bif = [-0.01673021647198665, 0.10252335834249446, 0.0017083092507381517, 1.186254546774468e-05, 4.493290701779e-08, 1.0698207143e-10, 1.7480643e-13, 2.081e-16, 1.8e-19]
bif_cs = cheb_series_struct((data_bif, 0), 8, -1.0, 1.0, 8)
data_big = [0.02246622324857452, 0.03736477545301955, 0.00044476218957212, 2.47080756363e-06, 7.91913533e-09, 1.649807e-11, 2.411e-14, 2e-17]
big_cs = cheb_series_struct((data_big, 0), 7, -1.0, 1.0, 7)
data_bif2 = [0.0998457269381604, 0.47862497786300556, 0.02515521196043301, 0.0005820693885232645, 7.4997659644377e-06, 6.13460287034e-08, 3.462753885e-10, 1.428891e-12, 4.4962e-15, 1.11e-17]
bif2_cs = cheb_series_struct((data_bif2, 0), 9, -1.0, 1.0, 9)
data_big2 = [0.03330566214551434, 0.16130921512319707, 0.006319007309613428, 0.0001187904568162517, 1.30453458862e-06, 9.3741259955e-09, 4.74580188e-11, 1.783107e-13, 5.167e-16, 1.1e-18]
big2_cs = cheb_series_struct((data_big2, 0), 9, -1.0, 1.0, 9)
data_aip = [-0.018751929779386754, -0.0091443848250055, 0.0009010457337825075, -0.00013941841272214914, 2.738158157852094e-05, -6.275042111995942e-06, 1.606484418483152e-06, -4.476392158510354e-07, 1.334635874651668e-07, -4.20735334263215e-08, 1.39021990246364e-08, -4.7831848068048e-09, 1.7047897907465e-09, -6.268389576018e-10, 2.369824276612e-10, -9.18641139267e-11, 3.64278543037e-11, -1.47475551725e-11, 6.0851006556e-12, -2.5552772234e-12, 1.090618725e-12, -4.725870319e-13, 2.076969064e-13, -9.24976214e-14, 4.17096723e-14, -1.90299093e-14, 8.7790676e-15, -4.0927557e-15, 1.9271068e-15, -9.160199e-16, 4.393567e-16, -2.125503e-16, 1.036735e-16, -5.09642e-17, 2.52377e-17, -1.25793e-17]
aip_cs = cheb_series_struct((data_aip, 0), 35, -1.0, 1.0, 17)
data_bip = [-0.08322047477943446, 0.01146118927371174, 0.00042896440718911, -0.0001490663937995, -1.307659726787e-05, 6.3275983961e-06, -4.2226696982e-07, -1.9147186298e-07, 6.453106284e-08, -7.84485467e-09, -9.6077216e-10, 7.0004713e-10, -1.7731789e-10, 2.272089e-11, 1.65404e-12, -1.85171e-12, 5.9576e-13, -1.2194e-13, 1.334e-14, 1.72e-15, -1.45e-15, 4.9e-16, -1.1e-16, 1e-17]
bip_cs = cheb_series_struct((data_bip, 0), 23, -1.0, 1.0, 14)
data_bip2 = [-0.11359673758598868, 0.00413814739478816, 0.0001353470622119332, 1.04273166530153e-05, 1.3474954767849e-06, 1.696537405438e-07, -1.00965008656e-08, -1.67291194937e-08, -4.5815364485e-09, 3.736681366e-10, 5.76693032e-10, 6.2181265e-11, -6.32941202e-11, -1.49150479e-11, 7.8896213e-12, 2.4960513e-12, -1.2130075e-12, -3.740493e-13, 2.237727e-13, 4.74902e-14, -4.52616e-14, -3.0172e-15, 9.1058e-15, -9.814e-16, -1.6429e-15, 5.533e-16, 2.175e-16, -1.737e-16, -1e-18]
bip2_cs = cheb_series_struct((data_bip2, 0), 28, -1.0, 1.0, 10)

def cheb_eval_mode_e(cs, x, mode, result):
    d = 0.0
    dd = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    if mode & 7 == 0:
        eval_order = cs.order
    else:
        eval_order = cs.order_sp
    for j in range(eval_order, 1 - 1, -1):
        temp = d
        d = y2 * d - dd + cs.c[0][cs.c[1] + j]
        dd = temp
    result.val = y * d - dd + 0.5 * cs.c[0][cs.c[1]]
    result.err = 2.220446049250313e-16 * abs(result.val) + abs(cs.c[0][cs.c[1] + eval_order])
    return 0

def airy_mod_phase(x, mode, mod, phase):
    result_m = gsl_sf_result_struct()
    result_p = gsl_sf_result_struct()
    if x < -2.0:
        z = _fdiv(16.0, x * x * x) + 1.0
        cheb_eval_mode_e(am21_cs, z, mode, result_m)
        cheb_eval_mode_e(ath1_cs, z, mode, result_p)
    elif x <= -1.0:
        z = (_fdiv(16.0, x * x * x) + 9.0) / 7.0
        cheb_eval_mode_e(am22_cs, z, mode, result_m)
        cheb_eval_mode_e(ath2_cs, z, mode, result_p)
    else:
        mod.val = 0.0
        mod.err = 0.0
        phase.val = 0.0
        phase.err = 0.0
        gsl_error('x is greater than 1.0', 1)
        return 1
    m = 0.3125 + result_m.val
    p = -0.625 + result_p.val
    sqx = _sqrt(-x)
    mod.val = _sqrt(m / sqx if sqx else _fdiv(m, sqx))
    mod.err = abs(mod.val) * (2.220446049250313e-16 + abs(result_m.err / result_m.val if result_m.val else _fdiv(result_m.err, result_m.val)))
    phase.val = 0.7853981633974483 - x * sqx * p
    phase.err = abs(phase.val) * (2.220446049250313e-16 + abs(result_p.err / result_p.val if result_p.val else _fdiv(result_p.err, result_p.val)))
    return 0

def airy_aie(x, mode, result):
    sqx = _sqrt(x)
    z = _fdiv(2.0, x * sqx) - 1.0
    y = _sqrt(sqx)
    result_c = gsl_sf_result_struct()
    cheb_eval_mode_e(aip_cs, z, mode, result_c)
    result.val = (0.28125 + result_c.val) / y if y else _fdiv(0.28125 + result_c.val, y)
    result.err = (result_c.err / y if y else _fdiv(result_c.err, y)) + 2.220446049250313e-16 * abs(result.val)
    return 0

def airy_bie(x, mode, result):
    ATR = 8.750690570848434
    BTR = -2.0938363213560542
    if x < 4.0:
        sqx = _sqrt(x)
        z = _fdiv(ATR, x * sqx) + BTR
        y = _sqrt(sqx)
        result_c = gsl_sf_result_struct()
        cheb_eval_mode_e(bip_cs, z, mode, result_c)
        result.val = (0.625 + result_c.val) / y if y else _fdiv(0.625 + result_c.val, y)
        result.err = (result_c.err / y if y else _fdiv(result_c.err, y)) + 2.220446049250313e-16 * abs(result.val)
    else:
        sqx = _sqrt(x)
        z = _fdiv(16.0, x * sqx) - 1.0
        y = _sqrt(sqx)
        result_c = gsl_sf_result_struct()
        cheb_eval_mode_e(bip2_cs, z, mode, result_c)
        result.val = (0.625 + result_c.val) / y if y else _fdiv(0.625 + result_c.val, y)
        result.err = (result_c.err / y if y else _fdiv(result_c.err, y)) + 2.220446049250313e-16 * abs(result.val)
    return 0

def gsl_sf_airy_Ai_e(x, mode, result):
    if x < -1.0:
        mod = gsl_sf_result_struct()
        theta = gsl_sf_result_struct()
        cos_result = gsl_sf_result_struct()
        stat_mp = airy_mod_phase(x, mode, mod, theta)
        stat_cos = gsl_sf_cos_err_e(theta.val, theta.err, cos_result)
        result.val = mod.val * cos_result.val
        result.err = abs(mod.val * cos_result.err) + abs(cos_result.val * mod.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_mp if stat_mp != 0 else stat_cos if stat_cos != 0 else 0
    elif x <= 1.0:
        z = x * x * x
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(aif_cs, z, mode, result_c0)
        cheb_eval_mode_e(aig_cs, z, mode, result_c1)
        result.val = 0.375 + (result_c0.val - x * (0.25 + result_c1.val))
        result.err = result_c0.err + abs(x * result_c1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        x32 = x * _sqrt(x)
        s = _exp(-2.0 * x32 / 3.0)
        result_aie = gsl_sf_result_struct()
        stat_aie = airy_aie(x, mode, result_aie)
        result.val = result_aie.val * s
        result.err = result_aie.err * s + result.val * x32 * 2.220446049250313e-16
        result.err += 2.220446049250313e-16 * abs(result.val)
        if abs(result.val) < 2.2250738585072014e-308:
            gsl_error('underflow', 15)
            return 15
        return stat_aie

def gsl_sf_airy_Ai_scaled_e(x, mode, result):
    if x < -1.0:
        mod = gsl_sf_result_struct()
        theta = gsl_sf_result_struct()
        cos_result = gsl_sf_result_struct()
        stat_mp = airy_mod_phase(x, mode, mod, theta)
        stat_cos = gsl_sf_cos_err_e(theta.val, theta.err, cos_result)
        result.val = mod.val * cos_result.val
        result.err = abs(mod.val * cos_result.err) + abs(cos_result.val * mod.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_mp if stat_mp != 0 else stat_cos if stat_cos != 0 else 0
    elif x <= 1.0:
        z = x * x * x
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(aif_cs, z, mode, result_c0)
        cheb_eval_mode_e(aig_cs, z, mode, result_c1)
        result.val = 0.375 + (result_c0.val - x * (0.25 + result_c1.val))
        result.err = result_c0.err + abs(x * result_c1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        if x > 0.0:
            scale = _exp(0.6666666666666666 * _sqrt(z))
            result.val *= scale
            result.err *= scale
        return 0
    else:
        return airy_aie(x, mode, result)

def gsl_sf_airy_Bi_e(x, mode, result):
    if x < -1.0:
        mod = gsl_sf_result_struct()
        theta = gsl_sf_result_struct()
        sin_result = gsl_sf_result_struct()
        stat_mp = airy_mod_phase(x, mode, mod, theta)
        stat_sin = gsl_sf_sin_err_e(theta.val, theta.err, sin_result)
        result.val = mod.val * sin_result.val
        result.err = abs(mod.val * sin_result.err) + abs(sin_result.val * mod.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_mp if stat_mp != 0 else stat_sin if stat_sin != 0 else 0
    elif x < 1.0:
        z = x * x * x
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif_cs, z, mode, result_c0)
        cheb_eval_mode_e(big_cs, z, mode, result_c1)
        result.val = 0.625 + result_c0.val + x * (0.4375 + result_c1.val)
        result.err = result_c0.err + abs(x * result_c1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x <= 2.0:
        z = (2.0 * x * x * x - 9.0) / 7.0
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif2_cs, z, mode, result_c0)
        cheb_eval_mode_e(big2_cs, z, mode, result_c1)
        result.val = 1.125 + result_c0.val + x * (0.625 + result_c1.val)
        result.err = result_c0.err + abs(x * result_c1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        y = 2.0 * x * _sqrt(x) / 3.0
        s = _exp(y)
        if y > 708.782712893384:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        else:
            result_bie = gsl_sf_result_struct()
            stat_bie = airy_bie(x, mode, result_bie)
            result.val = result_bie.val * s
            result.err = result_bie.err * s + abs(1.5 * y * (2.220446049250313e-16 * result.val))
            result.err += 2.220446049250313e-16 * abs(result.val)
            return stat_bie

def gsl_sf_airy_Bi_scaled_e(x, mode, result):
    if x < -1.0:
        mod = gsl_sf_result_struct()
        theta = gsl_sf_result_struct()
        sin_result = gsl_sf_result_struct()
        stat_mp = airy_mod_phase(x, mode, mod, theta)
        stat_sin = gsl_sf_sin_err_e(theta.val, theta.err, sin_result)
        result.val = mod.val * sin_result.val
        result.err = abs(mod.val * sin_result.err) + abs(sin_result.val * mod.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return stat_mp if stat_mp != 0 else stat_sin if stat_sin != 0 else 0
    elif x < 1.0:
        z = x * x * x
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif_cs, z, mode, result_c0)
        cheb_eval_mode_e(big_cs, z, mode, result_c1)
        result.val = 0.625 + result_c0.val + x * (0.4375 + result_c1.val)
        result.err = result_c0.err + abs(x * result_c1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        if x > 0.0:
            scale = _exp(-0.6666666666666666 * _sqrt(z))
            result.val *= scale
            result.err *= scale
        return 0
    elif x <= 2.0:
        x3 = x * x * x
        z = (2.0 * x3 - 9.0) / 7.0
        s = _exp(-0.6666666666666666 * _sqrt(x3))
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif2_cs, z, mode, result_c0)
        cheb_eval_mode_e(big2_cs, z, mode, result_c1)
        result.val = s * (1.125 + result_c0.val + x * (0.625 + result_c1.val))
        result.err = s * (result_c0.err + abs(x * result_c1.err))
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        return airy_bie(x, mode, result)

def gsl_sf_airy_Ai(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Ai_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Ai_e(x, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_airy_Ai_scaled(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Ai_scaled_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Ai_scaled_e(x, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_airy_Bi(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Bi_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Bi_e(x, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_airy_Bi_scaled(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Bi_scaled_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Bi_scaled_e(x, mode, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.trig_.sin_cos import gsl_sf_cos_err_e, gsl_sf_sin_err_e
