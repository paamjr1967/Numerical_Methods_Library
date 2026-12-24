"""Translated from specfunc/bessel_temme.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _cosh, _exp, _fdiv, _log, _sin, _sinh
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
g1_dat = [-1.145164083662683, 0.006360853113470843, 0.0018624519300720684, 0.0001528330858734535, 1.7017464011802038e-05, -6.459750292334725e-07, -5.181984843251938e-08, 4.518909289485818e-10, 3.243322737102087e-11, 6.830943402494752e-13, 2.8353502755172103e-14, -7.98839057693236e-16, -3.372667730077195e-17, -3.658633480921052e-20]
g1_cs = cheb_series_struct((g1_dat, 0), 13, -1.0, 1.0, 7)
g2_dat = [1.8826455249496719, -0.07749065839616752, -0.01825671484732493, 0.0006338030209074896, 7.62290543508729e-05, -9.550164756172044e-07, -8.892726810788635e-08, -1.9521334772319614e-09, -9.400305273588516e-11, 4.687513384953239e-12, 2.265853574692576e-13, -1.1725509698488015e-15, -7.044133820024522e-17, -2.4377878310107696e-18, -7.52252432182539e-20]
g2_cs = cheb_series_struct((g2_dat, 0), 14, -1.0, 1.0, 8)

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

def gsl_sf_temme_gamma(nu, g_1pnu, g_1mnu, g1, g2):
    anu = abs(nu)
    x = 4.0 * anu - 1.0
    r_g1 = gsl_sf_result_struct()
    r_g2 = gsl_sf_result_struct()
    cheb_eval_e(g1_cs, x, r_g1)
    cheb_eval_e(g2_cs, x, r_g2)
    g1[0][g1[1]] = r_g1.val
    g2[0][g2[1]] = r_g2.val
    g_1mnu[0][g_1mnu[1]] = _fdiv(1.0, r_g2.val + nu * r_g1.val)
    g_1pnu[0][g_1pnu[1]] = _fdiv(1.0, r_g2.val - nu * r_g1.val)
    return 0

def gsl_sf_bessel_Y_temme(nu, x, Ynu, Ynup1):
    max_iter = 15000
    half_x = 0.5 * x
    ln_half_x = _log(half_x)
    half_x_nu = _exp(nu * ln_half_x)
    pi_nu = 3.141592653589793 * nu
    alpha = pi_nu / 2.0
    sigma = -nu * ln_half_x
    sinrat = 1.0 if abs(pi_nu) < 2.220446049250313e-16 else _fdiv(pi_nu, _sin(pi_nu))
    sinhrat = 1.0 if abs(sigma) < 2.220446049250313e-16 else _sinh(sigma) / sigma if sigma else _fdiv(_sinh(sigma), sigma)
    sinhalf = 1.0 if abs(alpha) < 2.220446049250313e-16 else _sin(alpha) / alpha if alpha else _fdiv(_sin(alpha), alpha)
    sin_sqr = nu * 3.141592653589793 * 3.141592653589793 * 0.5 * sinhalf * sinhalf
    k = 0
    g_1pnu = [0.0]
    g_1mnu = [0.0]
    g1 = [0.0]
    g2 = [0.0]
    stat_g = gsl_sf_temme_gamma(nu, (g_1pnu, 0), (g_1mnu, 0), (g1, 0), (g2, 0))
    fk = 0.6366197723675814 * sinrat * (_cosh(sigma) * g1[0] - sinhrat * ln_half_x * g2[0])
    pk = (0.3183098861837907 / half_x_nu if half_x_nu else _fdiv(0.3183098861837907, half_x_nu)) * g_1pnu[0]
    qk = 0.3183098861837907 * half_x_nu * g_1mnu[0]
    hk = pk
    ck = 1.0
    sum0 = fk + sin_sqr * qk
    sum1 = pk
    while k < max_iter:
        k += 1
        fk = _fdiv(k * fk + pk + qk, k * k - nu * nu)
        ck *= -half_x * half_x / k if k else _fdiv(-half_x * half_x, k)
        pk = _fdiv(pk, k - nu)
        qk = _fdiv(qk, k + nu)
        gk = fk + sin_sqr * qk
        hk = -k * gk + pk
        del0 = ck * gk
        del1 = ck * hk
        sum0 += del0
        sum1 += del1
        if abs(del0) < 0.5 * (1.0 + abs(sum0)) * 2.220446049250313e-16:
            break
    Ynu.val = -sum0
    Ynu.err = (2.0 + 0.5 * k) * 2.220446049250313e-16 * abs(Ynu.val)
    Ynup1.val = -sum1 * 2.0 / x if x else _fdiv(-sum1 * 2.0, x)
    Ynup1.err = (2.0 + 0.5 * k) * 2.220446049250313e-16 * abs(Ynup1.val)
    stat_iter = 11 if k >= max_iter else 0
    return stat_iter if stat_iter != 0 else stat_g if stat_g != 0 else 0

def gsl_sf_bessel_K_scaled_temme(nu, x, K_nu, K_nup1, Kp_nu):
    max_iter = 15000
    half_x = 0.5 * x
    ln_half_x = _log(half_x)
    half_x_nu = _exp(nu * ln_half_x)
    pi_nu = 3.141592653589793 * nu
    sigma = -nu * ln_half_x
    sinrat = 1.0 if abs(pi_nu) < 2.220446049250313e-16 else _fdiv(pi_nu, _sin(pi_nu))
    sinhrat = 1.0 if abs(sigma) < 2.220446049250313e-16 else _sinh(sigma) / sigma if sigma else _fdiv(_sinh(sigma), sigma)
    ex = _exp(x)
    k = 0
    g_1pnu = [0.0]
    g_1mnu = [0.0]
    g1 = [0.0]
    g2 = [0.0]
    stat_g = gsl_sf_temme_gamma(nu, (g_1pnu, 0), (g_1mnu, 0), (g1, 0), (g2, 0))
    fk = sinrat * (_cosh(sigma) * g1[0] - sinhrat * ln_half_x * g2[0])
    pk = (0.5 / half_x_nu if half_x_nu else _fdiv(0.5, half_x_nu)) * g_1pnu[0]
    qk = 0.5 * half_x_nu * g_1mnu[0]
    hk = pk
    ck = 1.0
    sum0 = fk
    sum1 = hk
    while k < max_iter:
        k += 1
        fk = _fdiv(k * fk + pk + qk, k * k - nu * nu)
        ck *= half_x * half_x / k if k else _fdiv(half_x * half_x, k)
        pk = _fdiv(pk, k - nu)
        qk = _fdiv(qk, k + nu)
        hk = -k * fk + pk
        del0 = ck * fk
        del1 = ck * hk
        sum0 += del0
        sum1 += del1
        if abs(del0) < 0.5 * abs(sum0) * 2.220446049250313e-16:
            break
    K_nu[0][K_nu[1]] = sum0 * ex
    K_nup1[0][K_nup1[1]] = (sum1 * 2.0 / x if x else _fdiv(sum1 * 2.0, x)) * ex
    Kp_nu[0][Kp_nu[1]] = -K_nup1[0][K_nup1[1]] + (nu / x if x else _fdiv(nu, x)) * K_nu[0][K_nu[1]]
    stat_iter = 11 if k == max_iter else 0
    return stat_iter if stat_iter != 0 else stat_g if stat_g != 0 else 0
