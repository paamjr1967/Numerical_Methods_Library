"""Translated from specfunc/bessel_amp_phase.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _sqrt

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
bm0_data = [0.09284961637381645, -0.00142987707403484, 2.830579271257e-05, -1.43300611424e-06, 1.2028628046e-07, -1.397113013e-08, 2.04076188e-09, -3.5399669e-10, 7.024759e-11, -1.554107e-11, 3.76226e-12, -9.8282e-13, 2.7408e-13, -8.091e-14, 2.511e-14, -8.14e-15, 2.75e-15, -9.6e-16, 3.4e-16, -1.2e-16, 4e-17]
_gsl_sf_bessel_amp_phase_bm0_cs = cheb_series_struct((bm0_data, 0), 20, -1.0, 1.0, 10)
bth0_data = [-0.24639163774300119, 0.001737098307508963, -6.2183633402968e-05, 4.368050165742e-06, -4.56093019869e-07, 6.2197400101e-08, -1.0300442889e-08, 1.979526776e-09, -4.28198396e-10, 1.0203584e-10, -2.6363898e-11, 7.297935e-12, -2.144188e-12, 6.63693e-13, -2.15126e-13, 7.2659e-14, -2.5465e-14, 9.229e-15, -3.448e-15, 1.325e-15, -5.22e-16, 2.1e-16, -8.7e-17, 3.6e-17]
_gsl_sf_bessel_amp_phase_bth0_cs = cheb_series_struct((bth0_data, 0), 23, -1.0, 1.0, 12)
bm1_data = [0.1047362510931285, 0.00442443893702345, -5.661639504035e-05, 2.31349417339e-06, -1.7377182007e-07, 1.89320993e-08, -2.65416023e-09, 4.4740209e-10, -8.691795e-11, 1.891492e-11, -4.51884e-12, 1.16765e-12, -3.2265e-13, 9.45e-14, -2.913e-14, 9.39e-15, -3.15e-15, 1.09e-15, -3.9e-16, 1.4e-16, -5e-17]
_gsl_sf_bessel_amp_phase_bm1_cs = cheb_series_struct((bm1_data, 0), 20, -1.0, 1.0, 10)
bth1_data = [0.7406014102631385, -0.00457175565963769, 0.000119818510964326, -6.964561891648e-06, 6.55495621447e-07, -8.4066228945e-08, 1.3376886564e-08, -2.499565654e-09, 5.294951e-10, -1.24135944e-10, 3.1656485e-11, -8.66864e-12, 2.523758e-12, -7.75085e-13, 2.49527e-13, -8.3773e-14, 2.9205e-14, -1.0534e-14, 3.919e-15, -1.5e-15, 5.89e-16, -2.37e-16, 9.7e-17, -4e-17]
_gsl_sf_bessel_amp_phase_bth1_cs = cheb_series_struct((bth1_data, 0), 23, -1.0, 1.0, 12)

def gsl_sf_bessel_asymp_Mnu_e(nu, x, result):
    r = 2.0 * nu / x if x else _fdiv(2.0 * nu, x)
    r2 = r * r
    x2 = x * x
    term1 = (r2 - (1.0 / x2 if x2 else _fdiv(1.0, x2))) / 8.0
    term2 = (r2 - (1.0 / x2 if x2 else _fdiv(1.0, x2))) * (r2 - (9.0 / x2 if x2 else _fdiv(9.0, x2))) * 3.0 / 128.0
    Mnu2_c = 0.6366197723675814 * (1.0 + term1 + term2)
    result[0][result[1]] = _fdiv(_sqrt(Mnu2_c), _sqrt(x))
    return 0

def gsl_sf_bessel_asymp_thetanu_corr_e(nu, x, result):
    r = 2.0 * nu / x if x else _fdiv(2.0 * nu, x)
    r2 = r * r
    x2 = x * x
    term1 = x * (r2 - (1.0 / x2 if x2 else _fdiv(1.0, x2))) / 8.0
    term2 = x * (r2 - (1.0 / x2 if x2 else _fdiv(1.0, x2))) * (r2 - (25.0 / x2 if x2 else _fdiv(25.0, x2))) / 384.0
    result[0][result[1]] = -0.7853981633974483 + term1 + term2
    return 0
