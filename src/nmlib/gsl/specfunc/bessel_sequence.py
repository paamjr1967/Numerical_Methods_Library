"""Translated from specfunc/bessel_sequence.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Gerard Jungman
Author:  G. Jungman
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _ceil, _fdiv, _int, _pow
from .._types import gsl_sf_result_struct
_gsl_sf_bessel_sequence_Jnu_e_dx_array = [0.001, 0.03, 0.1]
_gsl_sf_bessel_sequence_Jnu_e_smalls = [0.01, 0.02, 0.4, 0.7, 1.3, 2.0, 2.5, 3.2, 3.5, 4.5, 6.0]

def rk_step(nu, x, dx, Jp, J):
    p_0 = Jp[0][Jp[1]]
    u_0 = J[0][J[1]]
    p_1 = dx * ((-p_0 / x if x else _fdiv(-p_0, x)) + (_fdiv(nu * nu, x * x) - 1.0) * u_0)
    u_1 = dx * p_0
    p_2 = dx * (_fdiv(-(p_0 + 0.5 * p_1), x + 0.5 * dx) + (_fdiv(nu * nu, (x + 0.5 * dx) * (x + 0.5 * dx)) - 1.0) * (u_0 + 0.5 * u_1))
    u_2 = dx * (p_0 + 0.5 * p_1)
    p_3 = dx * (_fdiv(-(p_0 + 0.5 * p_2), x + 0.5 * dx) + (_fdiv(nu * nu, (x + 0.5 * dx) * (x + 0.5 * dx)) - 1.0) * (u_0 + 0.5 * u_2))
    u_3 = dx * (p_0 + 0.5 * p_2)
    p_4 = dx * (_fdiv(-(p_0 + p_3), x + dx) + (_fdiv(nu * nu, (x + dx) * (x + dx)) - 1.0) * (u_0 + u_3))
    u_4 = dx * (p_0 + p_3)
    Jp[0][Jp[1]] = p_0 + p_1 / 6.0 + p_2 / 3.0 + p_3 / 3.0 + p_4 / 6.0
    J[0][J[1]] = u_0 + u_1 / 6.0 + u_2 / 3.0 + u_3 / 3.0 + u_4 / 6.0
    return 0

def gsl_sf_bessel_sequence_Jnu_e(nu, mode, size, v):
    v_b, v_o = v or _N
    if nu < 0.0:
        gsl_error('domain error', 1)
        return 1
    elif size == 0:
        gsl_error('error', 4)
        return 4
    else:
        goal = mode & 7
        dx_nominal = _gsl_sf_bessel_sequence_Jnu_e_dx_array[goal]
        cnu = _int(_ceil(nu))
        nu13 = _pow(nu, 0.3333333333333333)
        x_small = nu - nu13 if nu >= 10.0 else _gsl_sf_bessel_sequence_Jnu_e_smalls[cnu]
        J0 = gsl_sf_result_struct()
        J1 = gsl_sf_result_struct()
        Jp = [0.0]
        J = [0.0]
        i = 0
        x = v_b[v_o]
        gsl_sf_bessel_Jnu_e(nu, x, J0)
        v_b[v_o] = J0.val
        i += 1
        if x == 0.0:
            if v_b[v_o + 1] <= x:
                gsl_error('error', 5)
                return 5
            x = v_b[v_o + 1]
            gsl_sf_bessel_Jnu_e(nu, x, J0)
            v_b[v_o + 1] = J0.val
            i += 1
        while v_b[v_o + i] < x_small and i < size:
            if v_b[v_o + i] <= x:
                gsl_error('error', 5)
                return 5
            x = v_b[v_o + i]
            gsl_sf_bessel_Jnu_e(nu, x, J0)
            v_b[v_o + i] = J0.val
            i += 1
        gsl_sf_bessel_Jnu_e(nu + 1.0, x, J1)
        J[0] = J0.val
        Jp[0] = -J1.val + (nu / x if x else _fdiv(nu, x)) * J0.val
        while i < size:
            dv = v_b[v_o + i] - x
            Nd = _int(_ceil(dv / dx_nominal if dx_nominal else _fdiv(dv, dx_nominal)))
            dx = dv / Nd if Nd else _fdiv(dv, Nd)
            if v_b[v_o + i] <= x:
                gsl_error('error', 5)
                return 5
            j = 0
            xj = x
            while j < Nd:
                rk_step(nu, xj, dx, (Jp, 0), (J, 0))
                j += 1
                xj += dx
            x = v_b[v_o + i]
            v_b[v_o + i] = J[0]
            i += 1
        return 0
from .._err import gsl_error
from ..specfunc.bessel_Jnu import gsl_sf_bessel_Jnu_e
