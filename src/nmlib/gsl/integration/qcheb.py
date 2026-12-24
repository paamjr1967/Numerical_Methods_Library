"""Translated from integration/qcheb.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N
_gsl_integration_qcheb_x = [0.9914448613738104, 0.9659258262890683, 0.9238795325112868, 0.8660254037844386, 0.7933533402912352, 0.7071067811865475, 0.6087614290087205, 0.5, 0.3826834323650898, 0.2588190451025208, 0.1305261922200516]

def gsl_integration_qcheb(f, a, b, cheb12, cheb24):
    cheb12_b, cheb12_o = cheb12 or _N
    cheb24_b, cheb24_o = cheb24 or _N
    fval = [0.0] * 25
    v = [0.0] * 12
    center = 0.5 * (b + a)
    half_length = 0.5 * (b - a)
    fval[0] = 0.5 * f.function(b, f.params)
    fval[12] = f.function(center, f.params)
    fval[24] = 0.5 * f.function(a, f.params)
    for i in range(1, 12):
        j = 24 - i & 18446744073709551615
        u = half_length * _gsl_integration_qcheb_x[i - 1]
        fval[i] = f.function(center + u, f.params)
        fval[j] = f.function(center - u, f.params)
    for i in range(12):
        j = 24 - i & 18446744073709551615
        v[i] = fval[i] - fval[j]
        fval[i] = fval[i] + fval[j]
    alam1 = v[0] - v[8]
    alam2 = _gsl_integration_qcheb_x[5] * (v[2] - v[6] - v[10])
    cheb12_b[cheb12_o + 3] = alam1 + alam2
    cheb12_b[cheb12_o + 9] = alam1 - alam2
    alam1 = v[1] - v[7] - v[9]
    alam2 = v[3] - v[5] - v[11]
    alam = _gsl_integration_qcheb_x[2] * alam1 + _gsl_integration_qcheb_x[8] * alam2
    cheb24_b[cheb24_o + 3] = cheb12_b[cheb12_o + 3] + alam
    cheb24_b[cheb24_o + 21] = cheb12_b[cheb12_o + 3] - alam
    alam = _gsl_integration_qcheb_x[8] * alam1 - _gsl_integration_qcheb_x[2] * alam2
    cheb24_b[cheb24_o + 9] = cheb12_b[cheb12_o + 9] + alam
    cheb24_b[cheb24_o + 15] = cheb12_b[cheb12_o + 9] - alam
    part1 = _gsl_integration_qcheb_x[3] * v[4]
    part2 = _gsl_integration_qcheb_x[7] * v[8]
    part3 = _gsl_integration_qcheb_x[5] * v[6]
    alam1 = v[0] + part1 + part2
    alam2 = _gsl_integration_qcheb_x[1] * v[2] + part3 + _gsl_integration_qcheb_x[9] * v[10]
    cheb12_b[cheb12_o + 1] = alam1 + alam2
    cheb12_b[cheb12_o + 11] = alam1 - alam2
    alam1 = v[0] - part1 + part2
    alam2 = _gsl_integration_qcheb_x[9] * v[2] - part3 + _gsl_integration_qcheb_x[1] * v[10]
    cheb12_b[cheb12_o + 5] = alam1 + alam2
    cheb12_b[cheb12_o + 7] = alam1 - alam2
    alam = _gsl_integration_qcheb_x[0] * v[1] + _gsl_integration_qcheb_x[2] * v[3] + _gsl_integration_qcheb_x[4] * v[5] + _gsl_integration_qcheb_x[6] * v[7] + _gsl_integration_qcheb_x[8] * v[9] + _gsl_integration_qcheb_x[10] * v[11]
    cheb24_b[cheb24_o + 1] = cheb12_b[cheb12_o + 1] + alam
    cheb24_b[cheb24_o + 23] = cheb12_b[cheb12_o + 1] - alam
    alam = _gsl_integration_qcheb_x[10] * v[1] - _gsl_integration_qcheb_x[8] * v[3] + _gsl_integration_qcheb_x[6] * v[5] - _gsl_integration_qcheb_x[4] * v[7] + _gsl_integration_qcheb_x[2] * v[9] - _gsl_integration_qcheb_x[0] * v[11]
    cheb24_b[cheb24_o + 11] = cheb12_b[cheb12_o + 11] + alam
    cheb24_b[cheb24_o + 13] = cheb12_b[cheb12_o + 11] - alam
    alam = _gsl_integration_qcheb_x[4] * v[1] - _gsl_integration_qcheb_x[8] * v[3] - _gsl_integration_qcheb_x[0] * v[5] - _gsl_integration_qcheb_x[10] * v[7] + _gsl_integration_qcheb_x[2] * v[9] + _gsl_integration_qcheb_x[6] * v[11]
    cheb24_b[cheb24_o + 5] = cheb12_b[cheb12_o + 5] + alam
    cheb24_b[cheb24_o + 19] = cheb12_b[cheb12_o + 5] - alam
    alam = _gsl_integration_qcheb_x[6] * v[1] - _gsl_integration_qcheb_x[2] * v[3] - _gsl_integration_qcheb_x[10] * v[5] + _gsl_integration_qcheb_x[0] * v[7] - _gsl_integration_qcheb_x[8] * v[9] - _gsl_integration_qcheb_x[4] * v[11]
    cheb24_b[cheb24_o + 7] = cheb12_b[cheb12_o + 7] + alam
    cheb24_b[cheb24_o + 17] = cheb12_b[cheb12_o + 7] - alam
    for i in range(6):
        j = 12 - i & 18446744073709551615
        v[i] = fval[i] - fval[j]
        fval[i] = fval[i] + fval[j]
    alam1 = v[0] + _gsl_integration_qcheb_x[7] * v[4]
    alam2 = _gsl_integration_qcheb_x[3] * v[2]
    cheb12_b[cheb12_o + 2] = alam1 + alam2
    cheb12_b[cheb12_o + 10] = alam1 - alam2
    cheb12_b[cheb12_o + 6] = v[0] - v[4]
    alam = _gsl_integration_qcheb_x[1] * v[1] + _gsl_integration_qcheb_x[5] * v[3] + _gsl_integration_qcheb_x[9] * v[5]
    cheb24_b[cheb24_o + 2] = cheb12_b[cheb12_o + 2] + alam
    cheb24_b[cheb24_o + 22] = cheb12_b[cheb12_o + 2] - alam
    alam = _gsl_integration_qcheb_x[5] * (v[1] - v[3] - v[5])
    cheb24_b[cheb24_o + 6] = cheb12_b[cheb12_o + 6] + alam
    cheb24_b[cheb24_o + 18] = cheb12_b[cheb12_o + 6] - alam
    alam = _gsl_integration_qcheb_x[9] * v[1] - _gsl_integration_qcheb_x[5] * v[3] + _gsl_integration_qcheb_x[1] * v[5]
    cheb24_b[cheb24_o + 10] = cheb12_b[cheb12_o + 10] + alam
    cheb24_b[cheb24_o + 14] = cheb12_b[cheb12_o + 10] - alam
    for i in range(3):
        j = 6 - i & 18446744073709551615
        v[i] = fval[i] - fval[j]
        fval[i] = fval[i] + fval[j]
    cheb12_b[cheb12_o + 4] = v[0] + _gsl_integration_qcheb_x[7] * v[2]
    cheb12_b[cheb12_o + 8] = fval[0] - _gsl_integration_qcheb_x[7] * fval[2]
    alam = _gsl_integration_qcheb_x[3] * v[1]
    cheb24_b[cheb24_o + 4] = cheb12_b[cheb12_o + 4] + alam
    cheb24_b[cheb24_o + 20] = cheb12_b[cheb12_o + 4] - alam
    alam = _gsl_integration_qcheb_x[7] * fval[1] - fval[3]
    cheb24_b[cheb24_o + 8] = cheb12_b[cheb12_o + 8] + alam
    cheb24_b[cheb24_o + 16] = cheb12_b[cheb12_o + 8] - alam
    cheb12_b[cheb12_o] = fval[0] + fval[2]
    alam = fval[1] + fval[3]
    cheb24_b[cheb24_o] = cheb12_b[cheb12_o] + alam
    cheb24_b[cheb24_o + 24] = cheb12_b[cheb12_o] - alam
    cheb12_b[cheb12_o + 12] = v[0] - v[2]
    cheb24_b[cheb24_o + 12] = cheb12_b[cheb12_o + 12]
    for i in range(1, 12):
        cheb12_b[cheb12_o + i] *= 0.16666666666666666
    cheb12_b[cheb12_o] *= 0.08333333333333333
    cheb12_b[cheb12_o + 12] *= 0.08333333333333333
    for i in range(1, 24):
        cheb24_b[cheb24_o + i] *= 0.08333333333333333
    cheb24_b[cheb24_o] *= 0.041666666666666664
    cheb24_b[cheb24_o + 24] *= 0.041666666666666664
