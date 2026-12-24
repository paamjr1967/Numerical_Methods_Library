"""Translated from eigen/schur.c of the GNU Scientific Library 2.9.
Copyright (C) 2006, 2007 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def gsl_schur_gen_eigvals(A, B, wr1, wr2, wi, scale1, scale2):
    safemin = 2.2250738585072014e-306
    safemax = 1.0 / safemin if safemin else _fdiv(1.0, safemin)
    rtmin = _sqrt(safemin)
    rtmax = 1.0 / rtmin if rtmin else _fdiv(1.0, rtmin)
    anorm = (abs(A.data[0][A.data[1] + 0 * A.tda + 0]) + abs(A.data[0][A.data[1] + 1 * A.tda + 0]) if abs(A.data[0][A.data[1] + 0 * A.tda + 0]) + abs(A.data[0][A.data[1] + 1 * A.tda + 0]) > abs(A.data[0][A.data[1] + 0 * A.tda + 1]) + abs(A.data[0][A.data[1] + 1 * A.tda + 1]) else abs(A.data[0][A.data[1] + 0 * A.tda + 1]) + abs(A.data[0][A.data[1] + 1 * A.tda + 1])) if (abs(A.data[0][A.data[1] + 0 * A.tda + 0]) + abs(A.data[0][A.data[1] + 1 * A.tda + 0]) if abs(A.data[0][A.data[1] + 0 * A.tda + 0]) + abs(A.data[0][A.data[1] + 1 * A.tda + 0]) > abs(A.data[0][A.data[1] + 0 * A.tda + 1]) + abs(A.data[0][A.data[1] + 1 * A.tda + 1]) else abs(A.data[0][A.data[1] + 0 * A.tda + 1]) + abs(A.data[0][A.data[1] + 1 * A.tda + 1])) > safemin else safemin
    ascale = 1.0 / anorm if anorm else _fdiv(1.0, anorm)
    A11 = ascale * A.data[0][A.data[1] + 0 * A.tda + 0]
    A12 = ascale * A.data[0][A.data[1] + 0 * A.tda + 1]
    A21 = ascale * A.data[0][A.data[1] + 1 * A.tda + 0]
    A22 = ascale * A.data[0][A.data[1] + 1 * A.tda + 1]
    B11 = B.data[0][B.data[1] + 0 * B.tda + 0]
    B12 = B.data[0][B.data[1] + 0 * B.tda + 1]
    B22 = B.data[0][B.data[1] + 1 * B.tda + 1]
    bmin = rtmin * (abs(B11) if abs(B11) > (abs(B12) if abs(B12) > (abs(B22) if abs(B22) > rtmin else rtmin) else abs(B22) if abs(B22) > rtmin else rtmin) else abs(B12) if abs(B12) > (abs(B22) if abs(B22) > rtmin else rtmin) else abs(B22) if abs(B22) > rtmin else rtmin)
    if abs(B11) < bmin:
        B11 = (1 if B11 >= 0.0 else -1) * bmin
    if abs(B22) < bmin:
        B22 = (1 if B22 >= 0.0 else -1) * bmin
    bnorm = abs(B11) if abs(B11) > (abs(B12) + abs(B22) if abs(B12) + abs(B22) > safemin else safemin) else abs(B12) + abs(B22) if abs(B12) + abs(B22) > safemin else safemin
    bsize = abs(B11) if abs(B11) > abs(B22) else abs(B22)
    bscale = 1.0 / bsize if bsize else _fdiv(1.0, bsize)
    B11 *= bscale
    B12 *= bscale
    B22 *= bscale
    binv11 = 1.0 / B11 if B11 else _fdiv(1.0, B11)
    binv22 = 1.0 / B22 if B22 else _fdiv(1.0, B22)
    s1 = A11 * binv11
    s2 = A22 * binv22
    if abs(s1) <= abs(s2):
        as12 = A12 - s1 * B12
        as22 = A22 - s1 * B22
        ss = A21 * (binv11 * binv22)
        abi22 = as22 * binv22 - ss * B12
        pp = 0.5 * abi22
        shift = s1
    else:
        as12 = A12 - s2 * B12
        as11 = A11 - s2 * B11
        ss = A21 * (binv11 * binv22)
        abi22 = -ss * B12
        pp = 0.5 * (as11 * binv11 + abi22)
        shift = s2
    qq = ss * as12
    if abs(pp * rtmin) >= 1.0:
        discr = rtmin * pp * (rtmin * pp) + qq * safemin
        r = _sqrt(abs(discr)) * rtmax
    elif pp * pp + abs(qq) <= safemin:
        discr = rtmax * pp * (rtmax * pp) + qq * safemax
        r = _sqrt(abs(discr)) * rtmin
    else:
        discr = pp * pp + qq
        r = _sqrt(abs(discr))
    if discr >= 0.0 or r == 0.0:
        sum = pp + (1 if pp >= 0.0 else -1) * r
        diff = pp - (1 if pp >= 0.0 else -1) * r
        wbig = shift + sum
        wsmall = shift + diff
        if 0.5 * abs(wbig) > (abs(wsmall) if abs(wsmall) > safemin else safemin):
            wdet = (A11 * A22 - A12 * A21) * (binv11 * binv22)
            wsmall = wdet / wbig if wbig else _fdiv(wdet, wbig)
        if pp > abi22:
            wr1[0][wr1[1]] = wbig if wbig < wsmall else wsmall
            wr2[0][wr2[1]] = wbig if wbig > wsmall else wsmall
        else:
            wr1[0][wr1[1]] = wbig if wbig > wsmall else wsmall
            wr2[0][wr2[1]] = wbig if wbig < wsmall else wsmall
        wi[0][wi[1]] = 0.0
    else:
        wr1[0][wr1[1]] = shift + pp
        wr2[0][wr2[1]] = wr1[0][wr1[1]]
        wi[0][wi[1]] = r
    fuzzy1 = 1.00001
    c1 = bsize * (safemin * (1.0 if 1.0 > ascale else ascale))
    c2 = safemin * (1.0 if 1.0 > bnorm else bnorm)
    c3 = bsize * safemin
    if ascale <= 1.0 and bsize <= 1.0:
        c4 = 1.0 if 1.0 < (ascale / safemin if safemin else _fdiv(ascale, safemin)) * bsize else (ascale / safemin if safemin else _fdiv(ascale, safemin)) * bsize
    else:
        c4 = 1.0
    if ascale <= 1.0 or bsize <= 1.0:
        c5 = 1.0 if 1.0 < ascale * bsize else ascale * bsize
    else:
        c5 = 1.0
    wabs = abs(wr1[0][wr1[1]]) + abs(wi[0][wi[1]])
    wsize = safemin if safemin > (c1 if c1 > (fuzzy1 * (wabs * c2 + c3) if fuzzy1 * (wabs * c2 + c3) > (c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else fuzzy1 * (wabs * c2 + c3) if fuzzy1 * (wabs * c2 + c3) > (c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else c1 if c1 > (fuzzy1 * (wabs * c2 + c3) if fuzzy1 * (wabs * c2 + c3) > (c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else fuzzy1 * (wabs * c2 + c3) if fuzzy1 * (wabs * c2 + c3) > (c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)) else c4 if c4 < 0.5 * (wabs if wabs > c5 else c5) else 0.5 * (wabs if wabs > c5 else c5)
    if wsize != 1.0:
        wscale = 1.0 / wsize if wsize else _fdiv(1.0, wsize)
        if wsize > 1.0:
            scale1[0][scale1[1]] = (ascale if ascale > bsize else bsize) * wscale * (ascale if ascale < bsize else bsize)
        else:
            scale1[0][scale1[1]] = (ascale if ascale < bsize else bsize) * wscale * (ascale if ascale > bsize else bsize)
        wr1[0][wr1[1]] *= wscale
        if wi[0][wi[1]] != 0.0:
            wi[0][wi[1]] *= wscale
            wr2[0][wr2[1]] = wr1[0][wr1[1]]
            scale2[0][scale2[1]] = scale1[0][scale1[1]]
    else:
        scale1[0][scale1[1]] = ascale * bsize
        scale2[0][scale2[1]] = scale1[0][scale1[1]]
    if wi[0][wi[1]] == 0.0:
        wsize = safemin if safemin > (c1 if c1 > (fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) if fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) > (c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) if fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) > (c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else c1 if c1 > (fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) if fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) > (c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) if fuzzy1 * (abs(wr2[0][wr2[1]]) * c2 + c3) > (c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)) else c4 if c4 < 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5) else 0.5 * (abs(wr2[0][wr2[1]]) if abs(wr2[0][wr2[1]]) > c5 else c5)
        if wsize != 1.0:
            wscale = 1.0 / wsize if wsize else _fdiv(1.0, wsize)
            if wsize > 1.0:
                scale2[0][scale2[1]] = (ascale if ascale > bsize else bsize) * wscale * (ascale if ascale < bsize else bsize)
            else:
                scale2[0][scale2[1]] = (ascale if ascale < bsize else bsize) * wscale * (ascale if ascale > bsize else bsize)
            wr2[0][wr2[1]] *= wscale
        else:
            scale2[0][scale2[1]] = ascale * bsize
    return 0

def gsl_schur_solve_equation(ca, A, z, d1, d2, b, x, s, xnorm, smin):
    N = A.size1
    scale = 1.0
    if N == 1:
        c = ca * A.data[0][A.data[1] + 0 * A.tda + 0] - z * d1
        cnorm = abs(c)
        if cnorm < smin:
            c = smin
            cnorm = smin
        bnorm = abs(b.data[0][b.data[1] + 0 * b.stride])
        if cnorm < 1.0 and bnorm > 1.0:
            if bnorm > 2.2471164185778944e+307 * cnorm:
                scale = 1.0 / bnorm if bnorm else _fdiv(1.0, bnorm)
        gsl_vector_set(x, 0, b.data[0][b.data[1] + 0 * b.stride] * scale / c if c else _fdiv(b.data[0][b.data[1] + 0 * b.stride] * scale, c))
        xnorm[0][xnorm[1]] = abs(x.data[0][x.data[1] + 0 * x.stride])
    else:
        cr = [0.0] * 4
        ipivot = [0, 1, 2, 3, 1, 0, 3, 2, 2, 3, 0, 1, 3, 2, 1, 0]
        rswap = [0, 1, 0, 1]
        zswap = [0, 0, 1, 1]
        crv = (cr, 0)
        cr[0] = ca * A.data[0][A.data[1] + 0 * A.tda + 0] - z * d1
        cr[3] = ca * A.data[0][A.data[1] + 1 * A.tda + 1] - z * d2
        cr[1] = ca * A.data[0][A.data[1] + 1 * A.tda + 0]
        cr[2] = ca * A.data[0][A.data[1] + 0 * A.tda + 1]
        cmax = 0.0
        icmax = 0
        for j in range(4):
            if abs(crv[0][crv[1] + j]) > cmax:
                cmax = abs(crv[0][crv[1] + j])
                icmax = j
        bval1 = b.data[0][b.data[1] + 0 * b.stride]
        bval2 = b.data[0][b.data[1] + 1 * b.stride]
        if cmax < smin:
            bnorm = abs(bval1) if abs(bval1) > abs(bval2) else abs(bval2)
            if smin < 1.0 and bnorm > 1.0:
                if bnorm > 2.2471164185778944e+307 * smin:
                    scale = 1.0 / bnorm if bnorm else _fdiv(1.0, bnorm)
            temp = scale / smin if smin else _fdiv(scale, smin)
            gsl_vector_set(x, 0, temp * bval1)
            gsl_vector_set(x, 1, temp * bval2)
            xnorm[0][xnorm[1]] = temp * bnorm
            s[0][s[1]] = scale
            return 0
        ur11 = crv[0][crv[1] + icmax]
        cr21 = crv[0][crv[1] + ipivot[4 + icmax]]
        ur12 = crv[0][crv[1] + ipivot[8 + icmax]]
        cr22 = crv[0][crv[1] + ipivot[12 + icmax]]
        ur11r = 1.0 / ur11 if ur11 else _fdiv(1.0, ur11)
        lr21 = ur11r * cr21
        ur22 = cr22 - ur12 * lr21
        if abs(ur22) < smin:
            ur22 = smin
        if rswap[icmax]:
            b1 = bval2
            b2 = bval1
        else:
            b1 = bval1
            b2 = bval2
        b2 -= lr21 * b1
        bbnd = abs(b1 * (ur22 * ur11r)) if abs(b1 * (ur22 * ur11r)) > abs(b2) else abs(b2)
        if bbnd > 1.0 and abs(ur22) < 1.0:
            if bbnd >= 2.2471164185778944e+307 * abs(ur22):
                scale = 1.0 / bbnd if bbnd else _fdiv(1.0, bbnd)
        x2 = b2 * scale / ur22 if ur22 else _fdiv(b2 * scale, ur22)
        x1 = scale * b1 * ur11r - x2 * (ur11r * ur12)
        if zswap[icmax]:
            gsl_vector_set(x, 0, x2)
            gsl_vector_set(x, 1, x1)
        else:
            gsl_vector_set(x, 0, x1)
            gsl_vector_set(x, 1, x2)
        xnorm[0][xnorm[1]] = abs(x1) if abs(x1) > abs(x2) else abs(x2)
        if xnorm[0][xnorm[1]] > 1.0 and cmax > 1.0:
            if xnorm[0][xnorm[1]] > (2.2471164185778944e+307 / cmax if cmax else _fdiv(2.2471164185778944e+307, cmax)):
                temp = cmax / 2.2471164185778944e+307
                gsl_blas_dscal(temp, x)
                xnorm[0][xnorm[1]] *= temp
                scale *= temp
    s[0][s[1]] = scale
    return 0

def gsl_schur_solve_equation_z(ca, A, z, d1, d2, b, x, s, xnorm, smin):
    N = A.size1
    scale = 1.0
    if N == 1:
        bval = [0.0, 0.0]
        c = [0.0, 0.0]
        xval = [0.0, 0.0]
        tmp = [0.0, 0.0]
        cr = ca * A.data[0][A.data[1] + 0 * A.tda + 0] - z[0][z[1]] * d1
        ci = -z[0][z[1] + 1] * d1
        cnorm = abs(cr) + abs(ci)
        if cnorm < smin:
            cr = smin
            ci = 0.0
            cnorm = smin
        bval = gsl_vector_complex_get(b, 0)
        bnorm = abs(bval[0]) + abs(bval[1])
        if cnorm < 1.0 and bnorm > 1.0:
            if bnorm > 2.2471164185778944e+307 * cnorm:
                scale = 1.0 / bnorm if bnorm else _fdiv(1.0, bnorm)
        tmp[0] = scale * bval[0]
        tmp[1] = scale * bval[1]
        c[0] = cr
        c[1] = ci
        xval = gsl_complex_div(tmp, c)
        gsl_vector_complex_set(x, 0, xval)
        xnorm[0][xnorm[1]] = abs(xval[0]) + abs(xval[1])
    else:
        cr_1 = [0.0] * 4
        ci_1 = [0.0] * 4
        bval1 = [0.0, 0.0]
        bval2 = [0.0, 0.0]
        xval1 = [0.0, 0.0]
        xval2 = [0.0, 0.0]
        b1 = [0.0, 0.0]
        b2 = [0.0, 0.0]
        ipivot = [0, 1, 2, 3, 1, 0, 3, 2, 2, 3, 0, 1, 3, 2, 1, 0]
        rswap = [0, 1, 0, 1]
        zswap = [0, 0, 1, 1]
        civ = (ci_1, 0)
        crv = (cr_1, 0)
        cr_1[0] = ca * A.data[0][A.data[1] + 0 * A.tda + 0] - z[0][z[1]] * d1
        cr_1[3] = ca * A.data[0][A.data[1] + 1 * A.tda + 1] - z[0][z[1]] * d2
        cr_1[1] = ca * A.data[0][A.data[1] + 1 * A.tda + 0]
        cr_1[2] = ca * A.data[0][A.data[1] + 0 * A.tda + 1]
        ci_1[0] = -z[0][z[1] + 1] * d1
        ci_1[1] = 0.0
        ci_1[2] = 0.0
        ci_1[3] = -z[0][z[1] + 1] * d2
        cmax = 0.0
        icmax = 0
        for j in range(4):
            if abs(crv[0][crv[1] + j]) + abs(civ[0][civ[1] + j]) > cmax:
                cmax = abs(crv[0][crv[1] + j]) + abs(civ[0][civ[1] + j])
                icmax = j
        bval1 = gsl_vector_complex_get(b, 0)
        bval2 = gsl_vector_complex_get(b, 1)
        if cmax < smin:
            bnorm = abs(bval1[0]) + abs(bval1[1]) if abs(bval1[0]) + abs(bval1[1]) > abs(bval2[0]) + abs(bval2[1]) else abs(bval2[0]) + abs(bval2[1])
            if smin < 1.0 and bnorm > 1.0:
                if bnorm > 2.2471164185778944e+307 * smin:
                    scale = 1.0 / bnorm if bnorm else _fdiv(1.0, bnorm)
            temp = scale / smin if smin else _fdiv(scale, smin)
            xval1[:] = gsl_complex_mul_real(bval1, temp)
            xval2 = gsl_complex_mul_real(bval2, temp)
            gsl_vector_complex_set(x, 0, xval1)
            gsl_vector_complex_set(x, 1, xval2)
            xnorm[0][xnorm[1]] = temp * bnorm
            s[0][s[1]] = scale
            return 0
        ur11 = crv[0][crv[1] + icmax]
        ui11 = civ[0][civ[1] + icmax]
        cr21 = crv[0][crv[1] + ipivot[4 + icmax]]
        ci21 = civ[0][civ[1] + ipivot[4 + icmax]]
        ur12 = crv[0][crv[1] + ipivot[8 + icmax]]
        ui12 = civ[0][civ[1] + ipivot[8 + icmax]]
        cr22 = crv[0][crv[1] + ipivot[12 + icmax]]
        ci22 = civ[0][civ[1] + ipivot[12 + icmax]]
        if icmax == 0 or icmax == 3:
            if abs(ur11) > abs(ui11):
                temp = ui11 / ur11 if ur11 else _fdiv(ui11, ur11)
                ur11r = _fdiv(1.0, ur11 * (1.0 + temp * temp))
                ui11r = -temp * ur11r
            else:
                temp = ur11 / ui11 if ui11 else _fdiv(ur11, ui11)
                ui11r = _fdiv(-1.0, ui11 * (1.0 + temp * temp))
                ur11r = -temp * ui11r
            lr21 = cr21 * ur11r
            li21 = cr21 * ui11r
            ur12s = ur12 * ur11r
            ui12s = ur12 * ui11r
            ur22 = cr22 - ur12 * lr21
            ui22 = ci22 - ur12 * li21
        else:
            ur11r = 1.0 / ur11 if ur11 else _fdiv(1.0, ur11)
            ui11r = 0.0
            lr21 = cr21 * ur11r
            li21 = ci21 * ur11r
            ur12s = ur12 * ur11r
            ui12s = ui12 * ur11r
            ur22 = cr22 - ur12 * lr21 + ui12 * li21
            ui22 = -ur12 * li21 - ui12 * lr21
        u22abs = abs(ur22) + abs(ui22)
        if u22abs < smin:
            ur22 = smin
            ui22 = 0.0
        if rswap[icmax]:
            br2 = bval1[0]
            bi2 = bval1[1]
            br1 = bval2[0]
            bi1 = bval2[1]
        else:
            br1 = bval1[0]
            bi1 = bval1[1]
            br2 = bval2[0]
            bi2 = bval2[1]
        br2 += li21 * bi1 - lr21 * br1
        bi2 -= li21 * br1 + lr21 * bi1
        bbnd = (abs(br1) + abs(bi1)) * (u22abs * (abs(ur11r) + abs(ui11r))) if (abs(br1) + abs(bi1)) * (u22abs * (abs(ur11r) + abs(ui11r))) > abs(br2) + abs(bi2) else abs(br2) + abs(bi2)
        if bbnd > 1.0 and u22abs < 1.0:
            if bbnd >= 2.2471164185778944e+307 * u22abs:
                scale = 1.0 / bbnd if bbnd else _fdiv(1.0, bbnd)
                br1 *= scale
                bi1 *= scale
                br2 *= scale
                bi2 *= scale
        b1[0] = br2
        b1[1] = bi2
        b2[0] = ur22
        b2[1] = ui22
        xval2 = gsl_complex_div(b1, b2)
        xr1 = ur11r * br1 - ui11r * bi1 - ur12s * xval2[0] + ui12s * xval2[1]
        xi1 = ui11r * br1 + ur11r * bi1 - ui12s * xval2[0] - ur12s * xval2[1]
        xval1[0] = xr1
        xval1[1] = xi1
        if zswap[icmax]:
            gsl_vector_complex_set(x, 0, xval2)
            gsl_vector_complex_set(x, 1, xval1)
        else:
            gsl_vector_complex_set(x, 0, xval1)
            gsl_vector_complex_set(x, 1, xval2)
        xnorm[0][xnorm[1]] = abs(xval1[0]) + abs(xval1[1]) if abs(xval1[0]) + abs(xval1[1]) > abs(xval2[0]) + abs(xval2[1]) else abs(xval2[0]) + abs(xval2[1])
        if xnorm[0][xnorm[1]] > 1.0 and cmax > 1.0:
            if xnorm[0][xnorm[1]] > (2.2471164185778944e+307 / cmax if cmax else _fdiv(2.2471164185778944e+307, cmax)):
                temp = cmax / 2.2471164185778944e+307
                gsl_blas_zdscal(temp, x)
                xnorm[0][xnorm[1]] *= temp
                scale *= temp
    s[0][s[1]] = scale
    return 0
from ..blas.blas import gsl_blas_dscal, gsl_blas_zdscal
from ..complex.math import gsl_complex_div, gsl_complex_mul_real
from ..matrix.matrix import gsl_matrix_get
from ..vector.vector import gsl_vector_complex_get, gsl_vector_complex_set, gsl_vector_get, gsl_vector_set
