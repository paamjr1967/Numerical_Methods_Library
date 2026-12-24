"""Translated from specfunc/legendre_P.c of the GNU Scientific Library 2.9.
Copyright (C) 2009-2013 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt

def gsl_sf_legendre_array(norm, lmax, x, result_array):
    s = gsl_sf_legendre_array_e(norm, lmax, x, 1.0, result_array)
    return s

def gsl_sf_legendre_array_e(norm, lmax, x, csphase, result_array):
    result_array_b, result_array_o = result_array or _N
    nlm = gsl_sf_legendre_nlm(lmax)
    fac1 = 0.0
    fac2 = 0.0
    if norm == 3:
        s = legendre_array_none_e(lmax, x, csphase, result_array)
    else:
        s = legendre_array_schmidt_e(lmax, x, csphase, result_array)
    for i in range(nlm):
        pass
    if norm == 0 or norm == 3:
        return s
    elif norm == 1:
        fac1 = _fdiv(1.0, _sqrt(12.566370614359172))
        fac2 = _fdiv(1.0, _sqrt(25.132741228718345))
    elif norm == 2:
        fac1 = _fdiv(1.0, _sqrt(2.0))
        fac2 = _fdiv(1.0, _sqrt(4.0))
    twoellp1 = 1
    sqrts = (result_array_b, result_array_o + nlm)
    sqrts_b, sqrts_o = sqrts or _N
    for l in range(lmax + 1):
        result_array_b[result_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        for m in range(1, l + 1):
            result_array_b[result_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
        twoellp1 = twoellp1 + 2
    return s

def legendre_array_schmidt_e(lmax, x, csphase, result_array):
    result_array_b, result_array_o = result_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        eps = 1e-280
        u = _sqrt((1.0 - x) * (1.0 + x))
        nlm = gsl_sf_legendre_nlm(lmax)
        sqrts = (result_array_b, result_array_o + nlm)
        sqrts_b, sqrts_o = sqrts or _N
        legendre_sqrts(lmax, sqrts)
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        k = 1
        for l in range(2, lmax + 1):
            linv = _fdiv(1.0, float(l))
            k += l
            plm = (2.0 - linv) * x * pm1 - (1.0 - linv) * pm2
            result_array_b[result_array_o + k] = plm
            pm2 = pm1
            pm1 = plm
        pmm = _sqrt(2.0) * eps
        rescalem = 1.0 / eps if eps else _fdiv(1.0, eps)
        idxmm = 0
        for m in range(1, lmax):
            rescalem *= u
            idxmm += m + 1
            pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * m - 1)], sqrts_b[sqrts_o + 2 * m])
            result_array_b[result_array_o + idxmm] = pmm * rescalem
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * sqrts_b[sqrts_o + (2 * m + 1)] * pm2
            result_array_b[result_array_o + k] = pm1 * rescalem
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv(_fdiv(2 * l - 1 & 18446744073709551615, sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * x * pm1 - _fdiv(_fdiv(sqrts_b[sqrts_o + (l - m - 1)] * sqrts_b[sqrts_o + (l + m - 1)], sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * pm2
                result_array_b[result_array_o + k] = plm * rescalem
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, lmax)
        rescalem *= u
        idxmm += m + 1
        pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * lmax - 1)], sqrts_b[sqrts_o + 2 * lmax])
        result_array_b[result_array_o + idxmm] = pmm * rescalem
        return 0

def legendre_array_none_e(lmax, x, csphase, result_array):
    result_array_b, result_array_o = result_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        u = _sqrt((1.0 - x) * (1.0 + x))
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        k = 1
        for l in range(2, lmax + 1):
            k += l
            plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l - 1 & 18446744073709551615) * pm2, float(l))
            result_array_b[result_array_o + k] = plm
            pm2 = pm1
            pm1 = plm
        pmm = 1.0
        twomm1 = -1.0
        idxmm = 0
        for m in range(1, (lmax - 1 & 18446744073709551615) + 1):
            idxmm += m + 1
            twomm1 += 2.0
            pmm *= csphase * u * twomm1
            result_array_b[result_array_o + idxmm] = pmm
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * pmm * (2 * m + 1)
            result_array_b[result_array_o + k] = pm1
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l + m - 1 & 18446744073709551615) * pm2, float(l - m & 18446744073709551615))
                result_array_b[result_array_o + k] = plm
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, (lmax - 1 & 18446744073709551615) + 1)
        idxmm += m + 1
        twomm1 += 2.0
        pmm *= csphase * u * twomm1
        result_array_b[result_array_o + idxmm] = pmm
        return 0

def gsl_sf_legendre_deriv_array(norm, lmax, x, result_array, result_deriv_array):
    s = gsl_sf_legendre_deriv_array_e(norm, lmax, x, 1.0, result_array, result_deriv_array)
    return s

def gsl_sf_legendre_deriv_array_e(norm, lmax, x, csphase, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    nlm = gsl_sf_legendre_nlm(lmax)
    u = _sqrt((1.0 - x) * (1.0 + x))
    uinv = 1.0 / u if u else _fdiv(1.0, u)
    fac1 = 0.0
    fac2 = 0.0
    if norm == 3:
        s = legendre_deriv_array_none_e(lmax, x, csphase, result_array, result_deriv_array)
    else:
        s = legendre_deriv_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array)
    for i in range(nlm):
        result_deriv_array_b[result_deriv_array_o + i] *= -uinv
    if norm == 0 or norm == 3:
        return s
    elif norm == 1:
        fac1 = _fdiv(1.0, _sqrt(12.566370614359172))
        fac2 = _fdiv(1.0, _sqrt(25.132741228718345))
    elif norm == 2:
        fac1 = _fdiv(1.0, _sqrt(2.0))
        fac2 = _fdiv(1.0, _sqrt(4.0))
    twoellp1 = 1
    sqrts = (result_array_b, result_array_o + nlm)
    sqrts_b, sqrts_o = sqrts or _N
    for l in range(lmax + 1):
        result_array_b[result_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        for m in range(1, l + 1):
            result_array_b[result_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
            result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
        twoellp1 = twoellp1 + 2
    return s

def legendre_deriv_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        eps = 1e-280
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        xbyu = x * uinv
        nlm = gsl_sf_legendre_nlm(lmax)
        sqrts = (result_array_b, result_array_o + nlm)
        sqrts_b, sqrts_o = sqrts or _N
        legendre_sqrts(lmax, sqrts)
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        k = 1
        for l in range(2, lmax + 1):
            linv = _fdiv(1.0, float(l))
            k += l
            plm = (2.0 - linv) * x * pm1 - (1.0 - linv) * pm2
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = uinv * l * (x * plm - pm1)
            pm2 = pm1
            pm1 = plm
        pmm = _sqrt(2.0) * eps
        rescalem = 1.0 / eps if eps else _fdiv(1.0, eps)
        idxmm = 0
        for m in range(1, lmax):
            rescalem *= u
            idxmm += m + 1
            pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * m - 1)], sqrts_b[sqrts_o + 2 * m])
            result_array_b[result_array_o + idxmm] = pmm * rescalem
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * result_array_b[result_array_o + idxmm]
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * sqrts_b[sqrts_o + (2 * m + 1)] * pm2
            result_array_b[result_array_o + k] = pm1 * rescalem
            result_deriv_array_b[result_deriv_array_o + k] = uinv * ((m + 1.0) * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (2 * m + 1)] * result_array_b[result_array_o + idxmm])
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv(_fdiv(2 * l - 1 & 18446744073709551615, sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * x * pm1 - _fdiv(_fdiv(sqrts_b[sqrts_o + (l - m - 1)] * sqrts_b[sqrts_o + (l + m - 1)], sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * pm2
                result_array_b[result_array_o + k] = plm * rescalem
                result_deriv_array_b[result_deriv_array_o + k] = uinv * (l * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (l + m)] * sqrts_b[sqrts_o + (l - m)] * result_array_b[result_array_o + (k - l)])
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, lmax)
        rescalem *= u
        idxmm += m + 1
        pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * lmax - 1)], sqrts_b[sqrts_o + 2 * lmax])
        result_array_b[result_array_o + idxmm] = pmm * rescalem
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * xbyu * result_array_b[result_array_o + idxmm]
        return 0

def legendre_deriv_array_none_e(lmax, x, csphase, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        xbyu = x * uinv
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        k = 1
        for l in range(2, lmax + 1):
            k += l
            plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l - 1 & 18446744073709551615) * pm2, float(l))
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = -float(l) * (pm1 - x * plm) * uinv
            pm2 = pm1
            pm1 = plm
        pmm = 1.0
        twomm1 = -1.0
        idxmm = 0
        for m in range(1, (lmax - 1 & 18446744073709551615) + 1):
            idxmm += m + 1
            twomm1 += 2.0
            pmm *= csphase * u * twomm1
            result_array_b[result_array_o + idxmm] = pmm
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * pmm
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * pmm * (2 * m + 1)
            result_array_b[result_array_o + k] = pm1
            result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((2 * m + 1) * pmm - (m + 1) * x * pm1)
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l + m - 1 & 18446744073709551615) * pm2, float(l - m & 18446744073709551615))
                result_array_b[result_array_o + k] = plm
                result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((l + m) * pm1 - l * x * plm)
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, (lmax - 1 & 18446744073709551615) + 1)
        idxmm += m + 1
        twomm1 += 2.0
        pmm *= csphase * u * twomm1
        result_array_b[result_array_o + idxmm] = pmm
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * x * pmm * uinv
        return 0

def gsl_sf_legendre_deriv_alt_array(norm, lmax, x, result_array, result_deriv_array):
    s = gsl_sf_legendre_deriv_alt_array_e(norm, lmax, x, 1.0, result_array, result_deriv_array)
    return s

def gsl_sf_legendre_deriv_alt_array_e(norm, lmax, x, csphase, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    nlm = gsl_sf_legendre_nlm(lmax)
    fac1 = 0.0
    fac2 = 0.0
    if norm == 3:
        s = legendre_deriv_alt_array_none_e(lmax, x, csphase, result_array, result_deriv_array)
    else:
        s = legendre_deriv_alt_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array)
    if norm == 0 or norm == 3:
        return s
    elif norm == 1:
        fac1 = _fdiv(1.0, _sqrt(12.566370614359172))
        fac2 = _fdiv(1.0, _sqrt(25.132741228718345))
    elif norm == 2:
        fac1 = _fdiv(1.0, _sqrt(2.0))
        fac2 = _fdiv(1.0, _sqrt(4.0))
    twoellp1 = 1
    sqrts = (result_array_b, result_array_o + nlm)
    sqrts_b, sqrts_o = sqrts or _N
    for l in range(lmax + 1):
        result_array_b[result_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        for m in range(1, l + 1):
            result_array_b[result_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
            result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
        twoellp1 = twoellp1 + 2
    return s

def legendre_deriv_alt_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        eps = 1e-280
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        xbyu = x * uinv
        nlm = gsl_sf_legendre_nlm(lmax)
        sqrts = (result_array_b, result_array_o + nlm)
        sqrts_b, sqrts_o = sqrts or _N
        legendre_sqrts(lmax, sqrts)
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        k = 1
        for l in range(2, lmax + 1):
            linv = _fdiv(1.0, float(l))
            k += l
            plm = (2.0 - linv) * x * pm1 - (1.0 - linv) * pm2
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = uinv * l * (x * plm - pm1)
            pm2 = pm1
            pm1 = plm
        pmm = _sqrt(2.0) * eps
        rescalem = 1.0 / eps if eps else _fdiv(1.0, eps)
        idxmm = 0
        for m in range(1, lmax):
            rescalem *= u
            idxmm += m + 1
            pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * m - 1)], sqrts_b[sqrts_o + 2 * m])
            result_array_b[result_array_o + idxmm] = pmm * rescalem
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * result_array_b[result_array_o + idxmm]
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * sqrts_b[sqrts_o + (2 * m + 1)] * pm2
            result_array_b[result_array_o + k] = pm1 * rescalem
            result_deriv_array_b[result_deriv_array_o + k] = uinv * ((m + 1.0) * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (2 * m + 1)] * result_array_b[result_array_o + idxmm])
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv(_fdiv(2 * l - 1 & 18446744073709551615, sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * x * pm1 - _fdiv(_fdiv(sqrts_b[sqrts_o + (l - m - 1)] * sqrts_b[sqrts_o + (l + m - 1)], sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * pm2
                result_array_b[result_array_o + k] = plm * rescalem
                result_deriv_array_b[result_deriv_array_o + k] = uinv * (l * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (l + m)] * sqrts_b[sqrts_o + (l - m)] * result_array_b[result_array_o + (k - l)])
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, lmax)
        rescalem *= u
        idxmm += m + 1
        pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * lmax - 1)], sqrts_b[sqrts_o + 2 * lmax])
        result_array_b[result_array_o + idxmm] = pmm * rescalem
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * xbyu * result_array_b[result_array_o + idxmm]
        return 0

def legendre_deriv_alt_array_none_e(lmax, x, csphase, result_array, result_deriv_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        xbyu = x * uinv
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        k = 1
        for l in range(2, lmax + 1):
            k += l
            plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l - 1 & 18446744073709551615) * pm2, float(l))
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = -float(l) * (pm1 - x * plm) * uinv
            pm2 = pm1
            pm1 = plm
        pmm = 1.0
        twomm1 = -1.0
        idxmm = 0
        for m in range(1, (lmax - 1 & 18446744073709551615) + 1):
            idxmm += m + 1
            twomm1 += 2.0
            pmm *= csphase * u * twomm1
            result_array_b[result_array_o + idxmm] = pmm
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * pmm
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * pmm * (2 * m + 1)
            result_array_b[result_array_o + k] = pm1
            result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((2 * m + 1) * pmm - (m + 1) * x * pm1)
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l + m - 1 & 18446744073709551615) * pm2, float(l - m & 18446744073709551615))
                result_array_b[result_array_o + k] = plm
                result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((l + m) * pm1 - l * x * plm)
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, (lmax - 1 & 18446744073709551615) + 1)
        idxmm += m + 1
        twomm1 += 2.0
        pmm *= csphase * u * twomm1
        result_array_b[result_array_o + idxmm] = pmm
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * x * pmm * uinv
        return 0

def gsl_sf_legendre_deriv2_array(norm, lmax, x, result_array, result_deriv_array, result_deriv2_array):
    s = gsl_sf_legendre_deriv2_array_e(norm, lmax, x, 1.0, result_array, result_deriv_array, result_deriv2_array)
    return s

def gsl_sf_legendre_deriv2_array_e(norm, lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    nlm = gsl_sf_legendre_nlm(lmax)
    u = _sqrt((1.0 - x) * (1.0 + x))
    uinv = 1.0 / u if u else _fdiv(1.0, u)
    uinv2 = uinv * uinv
    fac1 = 0.0
    fac2 = 0.0
    if norm == 3:
        s = legendre_deriv2_array_none_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array)
    else:
        s = legendre_deriv2_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array)
    for i in range(nlm):
        dp = result_deriv_array_b[result_deriv_array_o + i]
        d2p = result_deriv2_array_b[result_deriv2_array_o + i]
        result_deriv2_array_b[result_deriv2_array_o + i] = (d2p - x * uinv * dp) * uinv2
        result_deriv_array_b[result_deriv_array_o + i] *= -uinv
    if norm == 0 or norm == 3:
        return s
    elif norm == 1:
        fac1 = _fdiv(1.0, _sqrt(12.566370614359172))
        fac2 = _fdiv(1.0, _sqrt(25.132741228718345))
    elif norm == 2:
        fac1 = _fdiv(1.0, _sqrt(2.0))
        fac2 = _fdiv(1.0, _sqrt(4.0))
    twoellp1 = 1
    sqrts = (result_array_b, result_array_o + nlm)
    sqrts_b, sqrts_o = sqrts or _N
    for l in range(lmax + 1):
        result_array_b[result_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        result_deriv2_array_b[result_deriv2_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        for m in range(1, l + 1):
            result_array_b[result_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
            result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
            result_deriv2_array_b[result_deriv2_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
        twoellp1 = twoellp1 + 2
    return s

def legendre_deriv2_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        eps = 1e-280
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        uinv2 = (1.0 / u if u else _fdiv(1.0, u)) / u if u else _fdiv(1.0 / u if u else _fdiv(1.0, u), u)
        xbyu = x * uinv
        nlm = gsl_sf_legendre_nlm(lmax)
        sqrts = (result_array_b, result_array_o + nlm)
        sqrts_b, sqrts_o = sqrts or _N
        legendre_sqrts(lmax, sqrts)
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        result_deriv2_array_b[result_deriv2_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        result_deriv2_array_b[result_deriv2_array_o + 1] = -x
        k = 1
        for l in range(2, lmax + 1):
            linv = _fdiv(1.0, float(l))
            k += l
            plm = (2.0 - linv) * x * pm1 - (1.0 - linv) * pm2
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = uinv * l * (x * plm - pm1)
            result_deriv2_array_b[result_deriv2_array_o + k] = -float(l) * (l + 1.0) * plm - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            pm2 = pm1
            pm1 = plm
        pmm = _sqrt(2.0) * eps
        rescalem = 1.0 / eps if eps else _fdiv(1.0, eps)
        idxmm = 0
        for m in range(1, lmax):
            rescalem *= u
            idxmm += m + 1
            pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * m - 1)], sqrts_b[sqrts_o + 2 * m])
            result_array_b[result_array_o + idxmm] = pmm * rescalem
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * result_array_b[result_array_o + idxmm]
            result_deriv2_array_b[result_deriv2_array_o + idxmm] = m * (uinv2 * m - (m + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * sqrts_b[sqrts_o + (2 * m + 1)] * pm2
            result_array_b[result_array_o + k] = pm1 * rescalem
            result_deriv_array_b[result_deriv_array_o + k] = uinv * ((m + 1.0) * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (2 * m + 1)] * result_array_b[result_array_o + idxmm])
            result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - (m + 1.0) * (m + 2.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv(_fdiv(2 * l - 1 & 18446744073709551615, sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * x * pm1 - _fdiv(_fdiv(sqrts_b[sqrts_o + (l - m - 1)] * sqrts_b[sqrts_o + (l + m - 1)], sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * pm2
                result_array_b[result_array_o + k] = plm * rescalem
                result_deriv_array_b[result_deriv_array_o + k] = uinv * (l * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (l + m)] * sqrts_b[sqrts_o + (l - m)] * result_array_b[result_array_o + (k - l)])
                result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - l * (l + 1.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, lmax)
        rescalem *= u
        idxmm += m + 1
        pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * lmax - 1)], sqrts_b[sqrts_o + 2 * lmax])
        result_array_b[result_array_o + idxmm] = pmm * rescalem
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * xbyu * result_array_b[result_array_o + idxmm]
        result_deriv2_array_b[result_deriv2_array_o + idxmm] = lmax * (uinv2 * lmax - (lmax + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
        return 0

def legendre_deriv2_array_none_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        uinv2 = (1.0 / u if u else _fdiv(1.0, u)) / u if u else _fdiv(1.0 / u if u else _fdiv(1.0, u), u)
        xbyu = x * uinv
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        result_deriv2_array_b[result_deriv2_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        result_deriv2_array_b[result_deriv2_array_o + 1] = -x
        k = 1
        for l in range(2, lmax + 1):
            k += l
            plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l - 1 & 18446744073709551615) * pm2, float(l))
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = -float(l) * (pm1 - x * plm) * uinv
            result_deriv2_array_b[result_deriv2_array_o + k] = -float(l) * (l + 1.0) * plm - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            pm2 = pm1
            pm1 = plm
        pmm = 1.0
        twomm1 = -1.0
        idxmm = 0
        for m in range(1, (lmax - 1 & 18446744073709551615) + 1):
            idxmm += m + 1
            twomm1 += 2.0
            pmm *= csphase * u * twomm1
            result_array_b[result_array_o + idxmm] = pmm
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * pmm
            result_deriv2_array_b[result_deriv2_array_o + idxmm] = m * (uinv2 * m - (m + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * pmm * (2 * m + 1)
            result_array_b[result_array_o + k] = pm1
            result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((2 * m + 1) * pmm - (m + 1) * x * pm1)
            result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - (m + 1.0) * (m + 2.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l + m - 1 & 18446744073709551615) * pm2, float(l - m & 18446744073709551615))
                result_array_b[result_array_o + k] = plm
                result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((l + m) * pm1 - l * x * plm)
                result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - l * (l + 1.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, (lmax - 1 & 18446744073709551615) + 1)
        idxmm += m + 1
        twomm1 += 2.0
        pmm *= csphase * u * twomm1
        result_array_b[result_array_o + idxmm] = pmm
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * x * pmm * uinv
        result_deriv2_array_b[result_deriv2_array_o + idxmm] = lmax * (uinv2 * lmax - (lmax + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
        return 0

def gsl_sf_legendre_deriv2_alt_array(norm, lmax, x, result_array, result_deriv_array, result_deriv2_array):
    s = gsl_sf_legendre_deriv2_alt_array_e(norm, lmax, x, 1.0, result_array, result_deriv_array, result_deriv2_array)
    return s

def gsl_sf_legendre_deriv2_alt_array_e(norm, lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    nlm = gsl_sf_legendre_nlm(lmax)
    fac1 = 0.0
    fac2 = 0.0
    if norm == 3:
        s = legendre_deriv2_alt_array_none_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array)
    else:
        s = legendre_deriv2_alt_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array)
    if norm == 0 or norm == 3:
        return s
    elif norm == 1:
        fac1 = _fdiv(1.0, _sqrt(12.566370614359172))
        fac2 = _fdiv(1.0, _sqrt(25.132741228718345))
    elif norm == 2:
        fac1 = _fdiv(1.0, _sqrt(2.0))
        fac2 = _fdiv(1.0, _sqrt(4.0))
    twoellp1 = 1
    sqrts = (result_array_b, result_array_o + nlm)
    sqrts_b, sqrts_o = sqrts or _N
    for l in range(lmax + 1):
        result_array_b[result_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        result_deriv2_array_b[result_deriv2_array_o + gsl_sf_legendre_array_index(l, 0)] *= sqrts_b[sqrts_o + twoellp1] * fac1
        for m in range(1, l + 1):
            result_array_b[result_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
            result_deriv_array_b[result_deriv_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
            result_deriv2_array_b[result_deriv2_array_o + gsl_sf_legendre_array_index(l, m)] *= sqrts_b[sqrts_o + twoellp1] * fac2
        twoellp1 = twoellp1 + 2
    return s

def legendre_deriv2_alt_array_schmidt_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        eps = 1e-280
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        uinv2 = (1.0 / u if u else _fdiv(1.0, u)) / u if u else _fdiv(1.0 / u if u else _fdiv(1.0, u), u)
        xbyu = x * uinv
        nlm = gsl_sf_legendre_nlm(lmax)
        sqrts = (result_array_b, result_array_o + nlm)
        sqrts_b, sqrts_o = sqrts or _N
        legendre_sqrts(lmax, sqrts)
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        result_deriv2_array_b[result_deriv2_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        result_deriv2_array_b[result_deriv2_array_o + 1] = -x
        k = 1
        for l in range(2, lmax + 1):
            linv = _fdiv(1.0, float(l))
            k += l
            plm = (2.0 - linv) * x * pm1 - (1.0 - linv) * pm2
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = uinv * l * (x * plm - pm1)
            result_deriv2_array_b[result_deriv2_array_o + k] = -float(l) * (l + 1.0) * plm - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            pm2 = pm1
            pm1 = plm
        pmm = _sqrt(2.0) * eps
        rescalem = 1.0 / eps if eps else _fdiv(1.0, eps)
        idxmm = 0
        for m in range(1, lmax):
            rescalem *= u
            idxmm += m + 1
            pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * m - 1)], sqrts_b[sqrts_o + 2 * m])
            result_array_b[result_array_o + idxmm] = pmm * rescalem
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * result_array_b[result_array_o + idxmm]
            result_deriv2_array_b[result_deriv2_array_o + idxmm] = m * (uinv2 * m - (m + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * sqrts_b[sqrts_o + (2 * m + 1)] * pm2
            result_array_b[result_array_o + k] = pm1 * rescalem
            result_deriv_array_b[result_deriv_array_o + k] = uinv * ((m + 1.0) * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (2 * m + 1)] * result_array_b[result_array_o + idxmm])
            result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - (m + 1.0) * (m + 2.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv(_fdiv(2 * l - 1 & 18446744073709551615, sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * x * pm1 - _fdiv(_fdiv(sqrts_b[sqrts_o + (l - m - 1)] * sqrts_b[sqrts_o + (l + m - 1)], sqrts_b[sqrts_o + (l + m)]), sqrts_b[sqrts_o + (l - m)]) * pm2
                result_array_b[result_array_o + k] = plm * rescalem
                result_deriv_array_b[result_deriv_array_o + k] = uinv * (l * x * result_array_b[result_array_o + k] - sqrts_b[sqrts_o + (l + m)] * sqrts_b[sqrts_o + (l - m)] * result_array_b[result_array_o + (k - l)])
                result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - l * (l + 1.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, lmax)
        rescalem *= u
        idxmm += m + 1
        pmm *= _fdiv(csphase * sqrts_b[sqrts_o + (2 * lmax - 1)], sqrts_b[sqrts_o + 2 * lmax])
        result_array_b[result_array_o + idxmm] = pmm * rescalem
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * xbyu * result_array_b[result_array_o + idxmm]
        result_deriv2_array_b[result_deriv2_array_o + idxmm] = lmax * (uinv2 * lmax - (lmax + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
        return 0

def legendre_deriv2_alt_array_none_e(lmax, x, csphase, result_array, result_deriv_array, result_deriv2_array):
    result_array_b, result_array_o = result_array or _N
    result_deriv_array_b, result_deriv_array_o = result_deriv_array or _N
    result_deriv2_array_b, result_deriv2_array_o = result_deriv2_array or _N
    if x > 1.0 or x < -1.0:
        gsl_error('x is outside [-1,1]', 1)
        return 1
    elif abs(x) == 1.0:
        gsl_error('x cannot equal 1 or -1 for derivative computation', 1)
        return 1
    elif csphase != 1.0 and csphase != -1.0:
        gsl_error('csphase has invalid value', 1)
        return 1
    else:
        u = _sqrt((1.0 - x) * (1.0 + x))
        uinv = 1.0 / u if u else _fdiv(1.0, u)
        uinv2 = (1.0 / u if u else _fdiv(1.0, u)) / u if u else _fdiv(1.0 / u if u else _fdiv(1.0, u), u)
        xbyu = x * uinv
        pm2 = 1.0
        pm1 = x
        result_array_b[result_array_o] = pm2
        result_deriv_array_b[result_deriv_array_o] = 0.0
        result_deriv2_array_b[result_deriv2_array_o] = 0.0
        if lmax == 0:
            return 0
        result_array_b[result_array_o + 1] = pm1
        result_deriv_array_b[result_deriv_array_o + 1] = -u
        result_deriv2_array_b[result_deriv2_array_o + 1] = -x
        k = 1
        for l in range(2, lmax + 1):
            k += l
            plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l - 1 & 18446744073709551615) * pm2, float(l))
            result_array_b[result_array_o + k] = plm
            result_deriv_array_b[result_deriv_array_o + k] = -float(l) * (pm1 - x * plm) * uinv
            result_deriv2_array_b[result_deriv2_array_o + k] = -float(l) * (l + 1.0) * plm - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            pm2 = pm1
            pm1 = plm
        pmm = 1.0
        twomm1 = -1.0
        idxmm = 0
        for m in range(1, (lmax - 1 & 18446744073709551615) + 1):
            idxmm += m + 1
            twomm1 += 2.0
            pmm *= csphase * u * twomm1
            result_array_b[result_array_o + idxmm] = pmm
            result_deriv_array_b[result_deriv_array_o + idxmm] = m * xbyu * pmm
            result_deriv2_array_b[result_deriv2_array_o + idxmm] = m * (uinv2 * m - (m + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
            pm2 = pmm
            k = idxmm + m + 1
            pm1 = x * pmm * (2 * m + 1)
            result_array_b[result_array_o + k] = pm1
            result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((2 * m + 1) * pmm - (m + 1) * x * pm1)
            result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - (m + 1.0) * (m + 2.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
            for l in range(m + 2, lmax + 1):
                k += l
                plm = _fdiv((2 * l - 1 & 18446744073709551615) * x * pm1 - (l + m - 1 & 18446744073709551615) * pm2, float(l - m & 18446744073709551615))
                result_array_b[result_array_o + k] = plm
                result_deriv_array_b[result_deriv_array_o + k] = -uinv * ((l + m) * pm1 - l * x * plm)
                result_deriv2_array_b[result_deriv2_array_o + k] = (m * m * uinv2 - l * (l + 1.0)) * result_array_b[result_array_o + k] - xbyu * result_deriv_array_b[result_deriv_array_o + k]
                pm2 = pm1
                pm1 = plm
        else:
            m = max(1, (lmax - 1 & 18446744073709551615) + 1)
        idxmm += m + 1
        twomm1 += 2.0
        pmm *= csphase * u * twomm1
        result_array_b[result_array_o + idxmm] = pmm
        result_deriv_array_b[result_deriv_array_o + idxmm] = lmax * x * pmm * uinv
        result_deriv2_array_b[result_deriv2_array_o + idxmm] = lmax * (uinv2 * lmax - (lmax + 1.0)) * result_array_b[result_array_o + idxmm] - xbyu * result_deriv_array_b[result_deriv_array_o + idxmm]
        return 0

def gsl_sf_legendre_nlm(lmax):
    return (lmax + 1) * (lmax + 2) // 2

def gsl_sf_legendre_array_n(lmax):
    nlm = gsl_sf_legendre_nlm(lmax)
    nsqrt = 2 * lmax + 2
    return nlm + nsqrt

def legendre_sqrts(lmax, array):
    array_b, array_o = array or _N
    for l in range(2 * lmax + 1 + 1):
        array_b[array_o + l] = _sqrt(float(l))
from .._err import gsl_error
from ..specfunc.inline import gsl_sf_legendre_array_index
