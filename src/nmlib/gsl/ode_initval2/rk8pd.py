"""Translated from ode-initval2/rk8pd.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _cpy, _fill, _ps
from .._types import gsl_odeiv2_step_type

class rk8pd_state_t(_Struct):
    __slots__ = ('k', 'ytmp', 'y0')

    def __init__(self, k=None, ytmp=None, y0=None):
        self.k = [None] * 13 if k is None else k
        self.ytmp = ytmp
        self.y0 = y0

    def copy(self):
        return rk8pd_state_t(list(self.k), self.ytmp, self.y0)
Abar = [0.041747491141530244, 0.0, 0.0, 0.0, 0.0, -0.05545232861123931, 0.2393128072011801, 0.703510669403443, -0.7597596138144609, 0.6605630309222863, 0.15818748251012332, -0.2381095387528628, 0.25]
A = [0.0295532136763535, 0.0, 0.0, 0.0, 0.0, -0.828606276487797, 0.3112409000511183, 2.467345190599887, -2.546941651841909, 1.4435485836767752, 0.07941559588112729, 0.044444444444444446]
ah = [0.05555555555555555, 0.08333333333333333, 0.125, 0.3125, 0.375, 0.1475, 0.465, 0.5648654513822595, 0.65, 0.9246562776405044]
b21 = 0.05555555555555555
b3 = [0.020833333333333332, 0.0625]
b4 = [0.03125, 0.0, 0.09375]
b5 = [0.3125, 0.0, -1.171875, 1.171875]
b6 = [0.0375, 0.0, 0.0, 0.1875, 0.15]
b7 = [0.04791013711111111, 0.0, 0.0, 0.11224871277777777, -0.02550567377777778, 0.012846823888888888]
b8 = [0.01691798978729228, 0.0, 0.0, 0.3878482784860432, 0.03597736985150033, 0.19697021421566607, -0.17271385234050185]
b9 = [0.0690957533591923, 0.0, 0.0, -0.6342479767288541, -0.16119757522460407, 0.13865030945882525, 0.9409286140357562, 0.21163632648194397]
b10 = [0.1835569968390454, 0.0, 0.0, -2.4687680843155926, -0.29128688781630047, -0.026473020233117376, 2.8478387641928005, 0.2813873314698498, 0.12374489986331466]
b11 = [-1.2154248173958881, 0.0, 0.0, 16.672608665945774, 0.915741828416818, -6.056605804357471, -16.00357359415618, 14.849303086297663, -13.371575735289849, 5.134182648179638]
b12 = [0.25886091643826425, 0.0, 0.0, -4.774485785489205, -0.4350930137770325, -3.0494833320722416, 5.5779200399360995, 6.15583158986104, -5.062104586736939, 2.193926173180679, 0.13462799865933495]
b13 = [0.8224275996265075, 0.0, 0.0, -11.658673257277664, -0.7576221166909362, 0.7139735881595816, 12.075774986890057, -2.127659113920403, 1.9901662070489554, -0.23428647154404028, 0.17589857770794226, 0.0]

def stepper_set_driver_null(vstate, d):
    return 0

def rk8pd_alloc(dim):
    state = rk8pd_state_t()
    if state is None:
        gsl_error('failed to allocate space for rk8pd_state', 8)
        return None
    state.ytmp = ([0.0] * dim, 0)
    if state.ytmp is None:
        gsl_error('failed to allocate space for ytmp', 8)
        return None
    state.y0 = ([0.0] * dim, 0)
    if state.y0 is None:
        gsl_error('failed to allocate space for y0', 8)
        return None
    for i in range(13):
        state.k[i] = ([0.0] * dim, 0)
        if state.k[i] is None:
            for j in range(i):
                pass
            gsl_error("failed to allocate space for k's", 8)
            return None
    return state

def rk8pd_apply(vstate, dim, t, h, y, yerr, dydt_in, dydt_out, sys):
    y_b, y_o = y or _N
    yerr_b, yerr_o = yerr or _N
    state = _ps(vstate, rk8pd_state_t)
    ytmp = state.ytmp
    ytmp_b, ytmp_o = ytmp or _N
    y0 = state.y0
    k1 = state.k[0]
    k1_b, k1_o = k1 or _N
    k2 = state.k[1]
    k2_b, k2_o = k2 or _N
    k3 = state.k[2]
    k3_b, k3_o = k3 or _N
    k4 = state.k[3]
    k4_b, k4_o = k4 or _N
    k5 = state.k[4]
    k5_b, k5_o = k5 or _N
    k6 = state.k[5]
    k6_b, k6_o = k6 or _N
    k7 = state.k[6]
    k7_b, k7_o = k7 or _N
    k8 = state.k[7]
    k8_b, k8_o = k8 or _N
    k9 = state.k[8]
    k9_b, k9_o = k9 or _N
    k10 = state.k[9]
    k10_b, k10_o = k10 or _N
    k11 = state.k[10]
    k11_b, k11_o = k11 or _N
    k12 = state.k[11]
    k12_b, k12_o = k12 or _N
    k13 = state.k[12]
    k13_b, k13_o = k13 or _N
    _cpy(y0, y, dim)
    if dydt_in is not None:
        _cpy(k1, dydt_in, dim)
    else:
        s = sys.function(t, y, k1, sys.params)
        if s != 0:
            return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + b21 * h * k1_b[k1_o + i]
    s = sys.function(t + ah[0] * h, ytmp, k2, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b3[0] * k1_b[k1_o + i] + b3[1] * k2_b[k2_o + i])
    s = sys.function(t + ah[1] * h, ytmp, k3, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b4[0] * k1_b[k1_o + i] + b4[2] * k3_b[k3_o + i])
    s = sys.function(t + ah[2] * h, ytmp, k4, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b5[0] * k1_b[k1_o + i] + b5[2] * k3_b[k3_o + i] + b5[3] * k4_b[k4_o + i])
    s = sys.function(t + ah[3] * h, ytmp, k5, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b6[0] * k1_b[k1_o + i] + b6[3] * k4_b[k4_o + i] + b6[4] * k5_b[k5_o + i])
    s = sys.function(t + ah[4] * h, ytmp, k6, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b7[0] * k1_b[k1_o + i] + b7[3] * k4_b[k4_o + i] + b7[4] * k5_b[k5_o + i] + b7[5] * k6_b[k6_o + i])
    s = sys.function(t + ah[5] * h, ytmp, k7, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b8[0] * k1_b[k1_o + i] + b8[3] * k4_b[k4_o + i] + b8[4] * k5_b[k5_o + i] + b8[5] * k6_b[k6_o + i] + b8[6] * k7_b[k7_o + i])
    s = sys.function(t + ah[6] * h, ytmp, k8, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b9[0] * k1_b[k1_o + i] + b9[3] * k4_b[k4_o + i] + b9[4] * k5_b[k5_o + i] + b9[5] * k6_b[k6_o + i] + b9[6] * k7_b[k7_o + i] + b9[7] * k8_b[k8_o + i])
    s = sys.function(t + ah[7] * h, ytmp, k9, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b10[0] * k1_b[k1_o + i] + b10[3] * k4_b[k4_o + i] + b10[4] * k5_b[k5_o + i] + b10[5] * k6_b[k6_o + i] + b10[6] * k7_b[k7_o + i] + b10[7] * k8_b[k8_o + i] + b10[8] * k9_b[k9_o + i])
    s = sys.function(t + ah[8] * h, ytmp, k10, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b11[0] * k1_b[k1_o + i] + b11[3] * k4_b[k4_o + i] + b11[4] * k5_b[k5_o + i] + b11[5] * k6_b[k6_o + i] + b11[6] * k7_b[k7_o + i] + b11[7] * k8_b[k8_o + i] + b11[8] * k9_b[k9_o + i] + b11[9] * k10_b[k10_o + i])
    s = sys.function(t + ah[9] * h, ytmp, k11, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b12[0] * k1_b[k1_o + i] + b12[3] * k4_b[k4_o + i] + b12[4] * k5_b[k5_o + i] + b12[5] * k6_b[k6_o + i] + b12[6] * k7_b[k7_o + i] + b12[7] * k8_b[k8_o + i] + b12[8] * k9_b[k9_o + i] + b12[9] * k10_b[k10_o + i] + b12[10] * k11_b[k11_o + i])
    s = sys.function(t + h, ytmp, k12, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ytmp_b[ytmp_o + i] = y_b[y_o + i] + h * (b13[0] * k1_b[k1_o + i] + b13[3] * k4_b[k4_o + i] + b13[4] * k5_b[k5_o + i] + b13[5] * k6_b[k6_o + i] + b13[6] * k7_b[k7_o + i] + b13[7] * k8_b[k8_o + i] + b13[8] * k9_b[k9_o + i] + b13[9] * k10_b[k10_o + i] + b13[10] * k11_b[k11_o + i] + b13[11] * k12_b[k12_o + i])
    s = sys.function(t + h, ytmp, k13, sys.params)
    if s != 0:
        return s
    for i in range(dim):
        ksum8 = Abar[0] * k1_b[k1_o + i] + Abar[5] * k6_b[k6_o + i] + Abar[6] * k7_b[k7_o + i] + Abar[7] * k8_b[k8_o + i] + Abar[8] * k9_b[k9_o + i] + Abar[9] * k10_b[k10_o + i] + Abar[10] * k11_b[k11_o + i] + Abar[11] * k12_b[k12_o + i] + Abar[12] * k13_b[k13_o + i]
        y_b[y_o + i] += h * ksum8
    if dydt_out is not None:
        s = sys.function(t + h, y, dydt_out, sys.params)
        if s != 0:
            _cpy(y, y0, dim)
            return s
    for i in range(dim):
        ksum8 = Abar[0] * k1_b[k1_o + i] + Abar[5] * k6_b[k6_o + i] + Abar[6] * k7_b[k7_o + i] + Abar[7] * k8_b[k8_o + i] + Abar[8] * k9_b[k9_o + i] + Abar[9] * k10_b[k10_o + i] + Abar[10] * k11_b[k11_o + i] + Abar[11] * k12_b[k12_o + i] + Abar[12] * k13_b[k13_o + i]
        ksum7 = A[0] * k1_b[k1_o + i] + A[5] * k6_b[k6_o + i] + A[6] * k7_b[k7_o + i] + A[7] * k8_b[k8_o + i] + A[8] * k9_b[k9_o + i] + A[9] * k10_b[k10_o + i] + A[10] * k11_b[k11_o + i] + A[11] * k12_b[k12_o + i]
        yerr_b[yerr_o + i] = h * (ksum7 - ksum8)
    return 0

def rk8pd_reset(vstate, dim):
    state = _ps(vstate, rk8pd_state_t)
    for i in range(13):
        _fill(state.k[i], dim, 0.0)
    _fill(state.y0, dim, 0.0)
    _fill(state.ytmp, dim, 0.0)
    return 0

def rk8pd_order(vstate):
    state = _ps(vstate, rk8pd_state_t)
    state = None
    return 8

def rk8pd_free(vstate):
    state = _ps(vstate, rk8pd_state_t)
    for i in range(13):
        pass
rk8pd_type = gsl_odeiv2_step_type('rk8pd', 1, 1, rk8pd_alloc, rk8pd_apply, stepper_set_driver_null, rk8pd_reset, rk8pd_order, rk8pd_free)
gsl_odeiv2_step_rk8pd = rk8pd_type
from .._err import gsl_error
