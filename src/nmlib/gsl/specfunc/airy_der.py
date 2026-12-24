"""Translated from specfunc/airy_der.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _cos, _exp, _fdiv, _inf, _sin, _sqrt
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
aif_data = [0.1052746122653141, 0.011836136281529979, 0.00012328104173225664, 6.226122563814e-07, 1.85298887844e-09, 3.63328873e-12, 5.04622e-15, 5.22e-18]
aif_cs = cheb_series_struct((aif_data, 0), 7, -1.0, 1.0, 7)
aig_data = [0.021233878150918668, 0.08631593033521441, 0.0017975947203832314, 1.4265499875550693e-05, 5.9437995283683e-08, 1.52403366479e-10, 2.6458766e-13, 3.31562e-16, 3.14e-19]
aig_cs = cheb_series_struct((aig_data, 0), 8, -1.0, 1.0, 8)
aip2_data = [0.006545769198971376, 0.0023833724120774593, -4.30700770220586e-05, 1.5629125858629e-06, -8.15417186163e-08, 5.4103738057e-09, -4.284130883e-10, 3.89497963e-11, -3.9623161e-12, 4.428184e-13, -5.36297e-14, 6.965e-15, -9.62e-16, 1.403e-16, -2.15e-17]
aip2_cs = cheb_series_struct((aip2_data, 0), 14, -1.0, 1.0, 9)
aip1_data = [0.035886509780830154, 0.011466857562776489, -0.00075920735838614, 8.69517610893841e-05, -1.28237294298592e-05, 2.2062695681038e-06, -4.222295185921e-07, 8.74686415726e-08, -1.92773588418e-08, 4.4668460054e-09, -1.0790108052e-09, 2.700029447e-10, -6.96480108e-11, 1.84489907e-11, -5.0027817e-12, 1.3852243e-12, -3.908218e-13, 1.121536e-13, -3.26862e-14, 9.6619e-15, -2.8935e-15, 8.77e-16, -2.688e-16, 8.32e-17, -2.6e-17]
aip1_cs = cheb_series_struct((aip1_data, 0), 24, -1.0, 1.0, 14)
bif_data = [0.11535367908285703, 0.020500789404919288, 0.0002135290278902876, 1.0783960614677e-06, 3.2094708833e-09, 6.2930407e-12, 8.7403e-15, 9e-18]
bif_cs = cheb_series_struct((bif_data, 0), 7, -1.0, 1.0, 7)
big_data = [-0.09719644041644354, 0.14950357684316706, 0.003113525387121326, 2.4708570579821297e-05, 1.02949627731379e-07, 2.63970373987e-10, 4.58279271e-13, 5.74283e-16, 5.44e-19]
big_cs = cheb_series_struct((big_data, 0), 8, -1.0, 1.0, 8)
bif2_data = [0.32349398760352205, 0.08629787153556356, 0.0029940255526553976, 5.1430528364661634e-05, 5.25840250036811e-07, 3.561751373958e-09, 1.7146864007e-11, 6.166352e-14, 1.71911e-16, 3.82e-19]
bif2_cs = cheb_series_struct((bif2_data, 0), 9, -1.0, 1.0, 9)
big2_data = [1.6062999463621295, 0.7449088819876089, 0.04701387386102774, 0.001228442206254824, 1.73222412256624e-05, 1.521901652368e-07, 9.113560249e-10, 3.9547918e-12, 1.30017e-14, 3.35e-17]
big2_cs = cheb_series_struct((big2_data, 0), 9, -1.0, 1.0, 9)
bip2_data = [-0.1326970544352663, -0.005684436260459775, -0.0001564360111961161, -1.136737203679562e-05, -1.43464350991284e-06, -1.8098531185164e-07, 9.26177343611e-09, 1.710005490721e-08, 4.76698163504e-09, -3.5195022023e-10, -5.8890614316e-10, -6.678499608e-11, 6.395565102e-11, 1.554529427e-11, -7.92397e-12, -2.58326243e-12, 1.21655048e-12, 3.8707207e-13, -2.2487045e-13, -4.953477e-14, 4.563782e-14, 3.32998e-15, -9.2175e-15, 9.4157e-16, 1.67154e-15, -5.5134e-16, -2.2369e-16, 1.7487e-16, 2.07e-18]
bip2_cs = cheb_series_struct((bip2_data, 0), 28, -1.0, 1.0, 14)
bip1_data = [-0.17291873510795538, -0.014935849298469436, -0.0005471104951678567, 0.0001537966292958408, 1.54353476192179e-05, -6.5434113851906e-06, 3.728082407879e-07, 2.072078388189e-07, -6.5817333647e-08, 7.4926746354e-09, 1.1101336884e-09, -7.265140553e-10, 1.78272356e-10, -2.17346352e-11, -2.0302035e-12, 1.9311827e-12, -6.044953e-13, 1.20945e-13, -1.25109e-14, -1.9917e-15, 1.5154e-15, -4.977e-16, 1.155e-16, -1.86e-17]
bip1_cs = cheb_series_struct((bip1_data, 0), 23, -1.0, 1.0, 13)
an22_data = [0.053741862962979434, -0.01266614358598832, -0.0011924334106593007, -0.0002032327627275655, -4.46468963075164e-05, -1.13359036053123e-05, -3.1641352378546e-06, -9.446708886149e-07, -2.966562236472e-07, -9.69118892024e-08, -3.26822538653e-08, -1.13144618964e-08, -4.0042691002e-09, -1.4440333684e-09, -5.292853746e-10, -1.967763374e-10, -7.40800096e-11, -2.82016314e-11, -1.08440066e-11, -4.2074801e-12, -1.645915e-12, -6.486827e-13, -2.574095e-13, -1.027889e-13, -4.12846e-14, -1.66711e-14, -6.7657e-15, -2.7585e-15, -1.1296e-15, -4.645e-16, -1.917e-16, -7.94e-17, -3.3e-17]
an22_cs = cheb_series_struct((an22_data, 0), 32, -1.0, 1.0, 18)
an21_data = [0.01983131552631694, -0.0029376249067087534, -0.0001136260695958196, -1.00554451087156e-05, -1.3048787116563e-06, -2.123881993151e-07, -4.02270833384e-08, -8.4996745953e-09, -1.9514839426e-09, -4.783865344e-10, -1.236733992e-10, -3.34137486e-11, -9.3702824e-12, -2.7130128e-12, -8.075954e-13, -2.463214e-13, -7.67656e-14, -2.43883e-14, -7.8831e-15, -2.5882e-15, -8.619e-16, -2.908e-16, -9.93e-17, -3.43e-17]
an21_cs = cheb_series_struct((an21_data, 0), 23, -1.0, 1.0, 12)
an20_data = [0.012673221714573803, -0.0005212847072615621, -5.267211114037e-06, -1.628202185026e-07, -9.0991442687e-09, -7.438647126e-10, -7.95494752e-11, -1.04050944e-11, -1.5932426e-12, -2.770648e-13, -5.35343e-14, -1.13062e-14, -2.5772e-15, -6.278e-16, -1.621e-16, -4.41e-17]
an20_cs = cheb_series_struct((an20_data, 0), 15, -1.0, 1.0, 8)
aph2_data = [-0.20570887197814652, 0.04221969613577719, 0.0020482560511207275, 0.0002607800735165006, 4.74824268004729e-05, 1.05102756431612e-05, 2.6353534014668e-06, 7.208824863499e-07, 2.103236664473e-07, 6.44975634555e-08, 2.05802377264e-08, 6.7836273921e-09, 2.2974015284e-09, 7.961306765e-10, 2.81386061e-10, 1.011749057e-10, 3.69306738e-11, 1.36615066e-11, 5.1142751e-12, 1.9351689e-12, 7.393607e-13, 2.849792e-13, 1.107281e-13, 4.33412e-14, 1.70801e-14, 6.7733e-15, 2.7017e-15, 1.0835e-15, 4.367e-16, 1.769e-16, 7.19e-17, 2.94e-17]
aph2_cs = cheb_series_struct((aph2_data, 0), 31, -1.0, 1.0, 16)
aph1_data = [-0.10241729080775717, 0.007169727514659125, 0.0001209959363122329, 7.336151284122e-06, 7.535382954272e-07, 1.041478171741e-07, 1.74358728519e-08, 3.3399795033e-09, 7.073075174e-10, 1.619187515e-10, 3.94539982e-11, 1.01192282e-11, 2.7092778e-12, 7.523806e-13, 2.156369e-13, 6.35283e-14, 1.91757e-14, 5.9143e-15, 1.8597e-15, 5.95e-16, 1.934e-16, 6.38e-17]
aph1_cs = cheb_series_struct((aph1_data, 0), 21, -1.0, 1.0, 10)
aph0_data = [-0.08558492411309332, 0.001121437886706526, 4.2721029353664e-06, 8.17607381483e-08, 3.3907645e-09, 2.253264423e-10, 2.06284209e-11, 2.3858763e-12, 3.301618e-13, 5.2701e-14, 9.4555e-15, 1.8709e-15, 4.024e-16, 9.3e-17, 2.29e-17]
aph0_cs = cheb_series_struct((aph0_data, 0), 14, -1.0, 1.0, 7)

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

def airy_deriv_mod_phase(x, mode, ampl, phi):
    pi34 = 2.356194490192345
    result_a = gsl_sf_result_struct()
    result_p = gsl_sf_result_struct()
    if x <= -4.0:
        z = _fdiv(128.0, x * x * x) + 1.0
        cheb_eval_mode_e(an20_cs, z, mode, result_a)
        cheb_eval_mode_e(aph0_cs, z, mode, result_p)
    elif x <= -2.0:
        z = (_fdiv(128.0, x * x * x) + 9.0) / 7.0
        cheb_eval_mode_e(an21_cs, z, mode, result_a)
        cheb_eval_mode_e(aph1_cs, z, mode, result_p)
    elif x <= -1.0:
        z = (_fdiv(16.0, x * x * x) + 9.0) / 7.0
        cheb_eval_mode_e(an22_cs, z, mode, result_a)
        cheb_eval_mode_e(aph2_cs, z, mode, result_p)
    else:
        ampl.val = 0.0
        ampl.err = 0.0
        phi.val = 0.0
        phi.err = 0.0
        gsl_error('x is greater than 1.0', 1)
        return 1
    a = 0.3125 + result_a.val
    p = -0.625 + result_p.val
    sqx = _sqrt(-x)
    ampl.val = _sqrt(a * sqx)
    ampl.err = abs(ampl.val) * (2.220446049250313e-16 + abs(result_a.err / result_a.val if result_a.val else _fdiv(result_a.err, result_a.val)))
    phi.val = pi34 - x * sqx * p
    phi.err = abs(phi.val) * (2.220446049250313e-16 + abs(result_p.err / result_p.val if result_p.val else _fdiv(result_p.err, result_p.val)))
    return 0

def gsl_sf_airy_Ai_deriv_scaled_e(x, mode, result):
    if x < -1.0:
        a = gsl_sf_result_struct()
        p = gsl_sf_result_struct()
        status_ap = airy_deriv_mod_phase(x, mode, a, p)
        c = _cos(p.val)
        result.val = a.val * c
        result.err = abs(result.val * p.err) + abs(c * a.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return status_ap
    elif x <= 1.0:
        x3 = x * x * x
        x2 = x * x
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(aif_cs, x3, mode, result_c0)
        cheb_eval_mode_e(aig_cs, x3, mode, result_c1)
        result.val = x2 * (0.125 + result_c0.val) - result_c1.val - 0.25
        result.err = abs(x2 * result_c0.val) + result_c1.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        if x > 3.666852862501036e-11:
            s = _exp(2.0 * x * _sqrt(x) / 3.0)
            result.val *= s
            result.err *= s
        return 0
    elif x <= 4.0:
        sqrtx = _sqrt(x)
        z = (_fdiv(16.0, x * sqrtx) - 9.0) / 7.0
        s = _sqrt(sqrtx)
        result_c0 = gsl_sf_result_struct()
        cheb_eval_mode_e(aip1_cs, z, mode, result_c0)
        result.val = -(0.28125 + result_c0.val) * s
        result.err = result_c0.err * s
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        sqrtx = _sqrt(x)
        z = _fdiv(16.0, x * sqrtx) - 1.0
        s = _sqrt(sqrtx)
        result_c0 = gsl_sf_result_struct()
        cheb_eval_mode_e(aip2_cs, z, mode, result_c0)
        result.val = -(0.28125 + result_c0.val) * s
        result.err = result_c0.err * s
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_airy_Ai_deriv_e(x, mode, result):
    if x < -1.0:
        a = gsl_sf_result_struct()
        p = gsl_sf_result_struct()
        status_ap = airy_deriv_mod_phase(x, mode, a, p)
        c = _cos(p.val)
        result.val = a.val * c
        result.err = abs(result.val * p.err) + abs(c * a.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return status_ap
    elif x < 1.0:
        x3 = x * x * x
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_mode_e(aif_cs, x3, mode, result_c1)
        cheb_eval_mode_e(aig_cs, x3, mode, result_c2)
        result.val = x * x * (0.125 + result_c1.val) - result_c2.val - 0.25
        result.err = abs(x * x * result_c1.err) + result_c2.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x * x * x < 1129107.343026012:
        result_aps = gsl_sf_result_struct()
        arg = -2.0 * x * _sqrt(x) / 3.0
        stat_a = gsl_sf_airy_Ai_deriv_scaled_e(x, mode, result_aps)
        stat_e = gsl_sf_exp_mult_err_e(arg, 1.5 * abs(arg * 2.220446049250313e-16), result_aps.val, result_aps.err, result)
        return stat_e if stat_e != 0 else stat_a if stat_a != 0 else 0
    else:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15

def gsl_sf_airy_Bi_deriv_scaled_e(x, mode, result):
    atr = 8.750690570848434
    btr = -2.0938363213560542
    if x < -1.0:
        a = gsl_sf_result_struct()
        p = gsl_sf_result_struct()
        status_ap = airy_deriv_mod_phase(x, mode, a, p)
        s = _sin(p.val)
        result.val = a.val * s
        result.err = abs(result.val * p.err) + abs(s * a.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return status_ap
    elif x < 1.0:
        x3 = x * x * x
        x2 = x * x
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif_cs, x3, mode, result_c1)
        cheb_eval_mode_e(big_cs, x3, mode, result_c2)
        result.val = x2 * (result_c1.val + 0.25) + result_c2.val + 0.5
        result.err = x2 * result_c1.err + result_c2.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        if x > 3.666852862501036e-11:
            s = _exp(-2.0 * x * _sqrt(x) / 3.0)
            result.val *= s
            result.err *= s
        return 0
    elif x < 2.0:
        z = (2.0 * x * x * x - 9.0) / 7.0
        s = _exp(-2.0 * x * _sqrt(x) / 3.0)
        result_c0 = gsl_sf_result_struct()
        result_c1 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif2_cs, z, mode, result_c0)
        cheb_eval_mode_e(big2_cs, z, mode, result_c1)
        result.val = s * (x * x * (0.25 + result_c0.val) + 0.5 + result_c1.val)
        result.err = s * (x * x * result_c0.err + result_c1.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 4.0:
        sqrtx = _sqrt(x)
        z = _fdiv(atr, x * sqrtx) + btr
        s = _sqrt(sqrtx)
        result_c0 = gsl_sf_result_struct()
        cheb_eval_mode_e(bip1_cs, z, mode, result_c0)
        result.val = s * (0.625 + result_c0.val)
        result.err = s * result_c0.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    else:
        sqrtx = _sqrt(x)
        z = _fdiv(16.0, x * sqrtx) - 1.0
        s = _sqrt(sqrtx)
        result_c0 = gsl_sf_result_struct()
        cheb_eval_mode_e(bip2_cs, z, mode, result_c0)
        result.val = s * (0.625 + result_c0.val)
        result.err = s * result_c0.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0

def gsl_sf_airy_Bi_deriv_e(x, mode, result):
    if x < -1.0:
        a = gsl_sf_result_struct()
        p = gsl_sf_result_struct()
        status_ap = airy_deriv_mod_phase(x, mode, a, p)
        s = _sin(p.val)
        result.val = a.val * s
        result.err = abs(result.val * p.err) + abs(s * a.err)
        result.err += 2.220446049250313e-16 * abs(result.val)
        return status_ap
    elif x < 1.0:
        x3 = x * x * x
        x2 = x * x
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif_cs, x3, mode, result_c1)
        cheb_eval_mode_e(big_cs, x3, mode, result_c2)
        result.val = x2 * (result_c1.val + 0.25) + result_c2.val + 0.5
        result.err = x2 * result_c1.err + result_c2.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 2.0:
        z = (2.0 * x * x * x - 9.0) / 7.0
        result_c1 = gsl_sf_result_struct()
        result_c2 = gsl_sf_result_struct()
        cheb_eval_mode_e(bif2_cs, z, mode, result_c1)
        cheb_eval_mode_e(big2_cs, z, mode, result_c2)
        result.val = x * x * (result_c1.val + 0.25) + result_c2.val + 0.5
        result.err = x * x * result_c1.err + result_c2.err
        result.err += 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x < 3.185251336522433e+205:
        result_bps = gsl_sf_result_struct()
        arg = 2.0 * (x * _sqrt(x) / 3.0)
        stat_b = gsl_sf_airy_Bi_deriv_scaled_e(x, mode, result_bps)
        stat_e = gsl_sf_exp_mult_err_e(arg, 1.5 * abs(arg * 2.220446049250313e-16), result_bps.val, result_bps.err, result)
        return stat_e if stat_e != 0 else stat_b if stat_b != 0 else 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def gsl_sf_airy_Ai_deriv_scaled(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Ai_deriv_scaled_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Ai_deriv_scaled_e(x, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_airy_Ai_deriv(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Ai_deriv_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Ai_deriv_e(x, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_airy_Bi_deriv_scaled(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Bi_deriv_scaled_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Bi_deriv_scaled_e(x, mode, &result)', status)
        return result.val
    return result.val

def gsl_sf_airy_Bi_deriv(x, mode):
    result = gsl_sf_result_struct()
    status = gsl_sf_airy_Bi_deriv_e(x, mode, result)
    if status != 0:
        gsl_error('gsl_sf_airy_Bi_deriv_e(x, mode, &result)', status)
        return result.val
    return result.val
from .._err import gsl_error
from ..specfunc.exp_.exp_mult import gsl_sf_exp_mult_err_e
