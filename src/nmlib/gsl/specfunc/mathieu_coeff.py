"""Translated from specfunc/mathieu_coeff.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Lowell Johnson
Author:  L. Johnson
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _idiv, _imod

def backward_recurse_c(aa, qq, xx, ff, gx, even_odd, ni):
    ff_b, ff_o = ff or _N
    g1 = gx[0][gx[1]]
    ff_b[ff_o + ni] = xx
    if even_odd == 0:
        for ii in range(ni):
            nn = 100 - ii - 1
            ff_b[ff_o + (ni - ii - 1)] = _fdiv(-1.0, ((4 * nn * nn - aa) / qq if qq else _fdiv(4 * nn * nn - aa, qq)) + ff_b[ff_o + (ni - ii)])
        if ni == 99:
            ff_b[ff_o] *= 2.0
    else:
        for ii in range(ni):
            nn = 100 - ii - 1
            ff_b[ff_o + (ni - ii - 1)] = _fdiv(-1.0, (((2 * nn + 1) * (2 * nn + 1) - aa) / qq if qq else _fdiv((2 * nn + 1) * (2 * nn + 1) - aa, qq)) + ff_b[ff_o + (ni - ii)])
    gx[0][gx[1]] = ff_b[ff_o] - g1

def backward_recurse_s(aa, qq, xx, ff, gx, even_odd, ni):
    ff_b, ff_o = ff or _N
    g1 = gx[0][gx[1]]
    ff_b[ff_o + ni] = xx
    if even_odd == 0:
        for ii in range(ni):
            nn = 100 - ii - 1
            ff_b[ff_o + (ni - ii - 1)] = _fdiv(-1.0, ((4 * (nn + 1) * (nn + 1) - aa) / qq if qq else _fdiv(4 * (nn + 1) * (nn + 1) - aa, qq)) + ff_b[ff_o + (ni - ii)])
    else:
        for ii in range(ni):
            nn = 100 - ii - 1
            ff_b[ff_o + (ni - ii - 1)] = _fdiv(-1.0, (((2 * nn + 1) * (2 * nn + 1) - aa) / qq if qq else _fdiv((2 * nn + 1) * (2 * nn + 1) - aa, qq)) + ff_b[ff_o + (ni - ii)])
    gx[0][gx[1]] = ff_b[ff_o] - g1

def gsl_sf_mathieu_a_coeff(order, qq, aa, coeff):
    coeff_b, coeff_o = coeff or _N
    g1 = [0.0]
    g2 = [0.0]
    ff = [0.0] * 100
    eps = 1e-14
    coeff_b[coeff_o] = 1.0
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    if order > 100:
        return -1
    if qq == 0.0:
        for ii in range(100):
            coeff_b[coeff_o + ii] = 0.0
        else:
            ii = max(0, 100)
        coeff_b[coeff_o + _idiv(order, 2)] = 1.0
        return 0
    if order < 5:
        nn = 0
        sum = 0.0
        if even_odd == 0:
            ratio = aa / qq if qq else _fdiv(aa, qq)
        else:
            ratio = (aa - 1.0 - qq) / qq if qq else _fdiv(aa - 1.0 - qq, qq)
    else:
        if even_odd == 0:
            coeff_b[coeff_o + 1] = aa / qq if qq else _fdiv(aa, qq)
            coeff_b[coeff_o + 2] = ((aa - 4.0) / qq if qq else _fdiv(aa - 4.0, qq)) * coeff_b[coeff_o + 1] - 2.0
            sum = coeff_b[coeff_o] + coeff_b[coeff_o + 1] + coeff_b[coeff_o + 2]
            for ii in range(3, _idiv(order, 2) + 1):
                coeff_b[coeff_o + ii] = ((aa - 4 * (ii - 1) * (ii - 1)) / qq if qq else _fdiv(aa - 4 * (ii - 1) * (ii - 1), qq)) * coeff_b[coeff_o + (ii - 1)] - coeff_b[coeff_o + (ii - 2)]
                sum += coeff_b[coeff_o + ii]
            else:
                ii = max(3, _idiv(order, 2) + 1)
        else:
            coeff_b[coeff_o + 1] = ((aa - 1.0) / qq if qq else _fdiv(aa - 1.0, qq)) - 1.0
            sum = coeff_b[coeff_o] + coeff_b[coeff_o + 1]
            for ii in range(2, _idiv(order, 2) + 1):
                coeff_b[coeff_o + ii] = ((aa - (2 * ii - 1) * (2 * ii - 1)) / qq if qq else _fdiv(aa - (2 * ii - 1) * (2 * ii - 1), qq)) * coeff_b[coeff_o + (ii - 1)] - coeff_b[coeff_o + (ii - 2)]
                sum += coeff_b[coeff_o + ii]
            else:
                ii = max(2, _idiv(order, 2) + 1)
        nn = ii - 1
        ratio = _fdiv(coeff_b[coeff_o + nn], coeff_b[coeff_o + (nn - 1)])
    ni = 100 - nn - 1
    if even_odd == 0:
        x1 = -qq / 40000.0
    else:
        x1 = -qq / 40401.0
    g1[0] = ratio
    backward_recurse_c(aa, qq, x1, (ff, 0), (g1, 0), even_odd, ni)
    x2 = g1[0]
    g2[0] = ratio
    backward_recurse_c(aa, qq, x2, (ff, 0), (g2, 0), even_odd, ni)
    while True:
        e1 = g1[0] - x1
        e2 = g2[0] - x2
        de = e1 - e2
        if abs(de) < eps:
            break
        xh = (e1 * x2 - e2 * x1) / de if de else _fdiv(e1 * x2 - e2 * x1, de)
        x1 = x2
        g1[0] = g2[0]
        x2 = xh
        g2[0] = ratio
        backward_recurse_c(aa, qq, x2, (ff, 0), (g2, 0), even_odd, ni)
    sum += coeff_b[coeff_o + nn]
    ii = nn + 1
    while ii < 100:
        coeff_b[coeff_o + ii] = ff[ii - nn - 1] * coeff_b[coeff_o + (ii - 1)]
        sum += coeff_b[coeff_o + ii]
        if abs(coeff_b[coeff_o + ii]) < 1e-20:
            while ii < 100:
                coeff_b[coeff_o + ((ii := (ii + 1)) - 1)] = 0.0
        ii += 1
    for ii in range(100):
        coeff_b[coeff_o + ii] = coeff_b[coeff_o + ii] / sum if sum else _fdiv(coeff_b[coeff_o + ii], sum)
    else:
        ii = max(0, 100)
    return 0

def gsl_sf_mathieu_b_coeff(order, qq, aa, coeff):
    coeff_b, coeff_o = coeff or _N
    g1 = [0.0]
    g2 = [0.0]
    ff = [0.0] * 100
    eps = 1e-10
    coeff_b[coeff_o] = 1.0
    even_odd = 0
    if _imod(order, 2) != 0:
        even_odd = 1
    if order > 100:
        return -1
    if qq == 0.0:
        for ii in range(100):
            coeff_b[coeff_o + ii] = 0.0
        else:
            ii = max(0, 100)
        coeff_b[coeff_o + _idiv(order - 1, 2)] = 1.0
        return 0
    if order < 5:
        nn = 0
        sum = 0.0
        if even_odd == 0:
            ratio = (aa - 4.0) / qq if qq else _fdiv(aa - 4.0, qq)
        else:
            ratio = (aa - 1.0 - qq) / qq if qq else _fdiv(aa - 1.0 - qq, qq)
    else:
        if even_odd == 0:
            coeff_b[coeff_o + 1] = (aa - 4.0) / qq if qq else _fdiv(aa - 4.0, qq)
            sum = 2.0 * coeff_b[coeff_o] + 4.0 * coeff_b[coeff_o + 1]
            for ii in range(2, _idiv(order, 2)):
                coeff_b[coeff_o + ii] = ((aa - 4 * ii * ii) / qq if qq else _fdiv(aa - 4 * ii * ii, qq)) * coeff_b[coeff_o + (ii - 1)] - coeff_b[coeff_o + (ii - 2)]
                sum += 2 * (ii + 1) * coeff_b[coeff_o + ii]
            else:
                ii = max(2, _idiv(order, 2))
        else:
            coeff_b[coeff_o + 1] = ((aa - 1.0) / qq if qq else _fdiv(aa - 1.0, qq)) + 1.0
            sum = coeff_b[coeff_o] + 3.0 * coeff_b[coeff_o + 1]
            for ii in range(2, _idiv(order, 2) + 1):
                coeff_b[coeff_o + ii] = ((aa - (2 * ii - 1) * (2 * ii - 1)) / qq if qq else _fdiv(aa - (2 * ii - 1) * (2 * ii - 1), qq)) * coeff_b[coeff_o + (ii - 1)] - coeff_b[coeff_o + (ii - 2)]
                sum += (2 * (ii + 1) - 1) * coeff_b[coeff_o + ii]
            else:
                ii = max(2, _idiv(order, 2) + 1)
        nn = ii - 1
        ratio = _fdiv(coeff_b[coeff_o + nn], coeff_b[coeff_o + (nn - 1)])
    ni = 100 - nn - 1
    if even_odd == 0:
        x1 = -qq / 40804.0
    else:
        x1 = -qq / 40401.0
    g1[0] = ratio
    backward_recurse_s(aa, qq, x1, (ff, 0), (g1, 0), even_odd, ni)
    x2 = g1[0]
    g2[0] = ratio
    backward_recurse_s(aa, qq, x2, (ff, 0), (g2, 0), even_odd, ni)
    while True:
        e1 = g1[0] - x1
        e2 = g2[0] - x2
        de = e1 - e2
        if abs(de) < eps:
            break
        xh = (e1 * x2 - e2 * x1) / de if de else _fdiv(e1 * x2 - e2 * x1, de)
        x1 = x2
        g1[0] = g2[0]
        x2 = xh
        g2[0] = ratio
        backward_recurse_s(aa, qq, x2, (ff, 0), (g2, 0), even_odd, ni)
    sum += 2 * (nn + 1) * coeff_b[coeff_o + nn]
    ii = nn + 1
    while ii < 100:
        coeff_b[coeff_o + ii] = ff[ii - nn - 1] * coeff_b[coeff_o + (ii - 1)]
        sum += 2 * (ii + 1) * coeff_b[coeff_o + ii]
        if abs(coeff_b[coeff_o + ii]) < 1e-20:
            while ii < 100:
                coeff_b[coeff_o + ((ii := (ii + 1)) - 1)] = 0.0
        ii += 1
    for ii in range(100):
        coeff_b[coeff_o + ii] = coeff_b[coeff_o + ii] / sum if sum else _fdiv(coeff_b[coeff_o + ii], sum)
    else:
        ii = max(0, 100)
    return 0
