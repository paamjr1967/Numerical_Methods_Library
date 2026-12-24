"""Translated from integration/romberg.c of the GNU Scientific Library 2.9.
Copyright (C) 2018 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import gsl_integration_romberg_workspace

def gsl_integration_romberg_alloc(n):
    if n < 1:
        gsl_error('workspace size n must be at least 1', 1)
        return None
    w = gsl_integration_romberg_workspace()
    if w is None:
        gsl_error('unable to allocate workspace', 8)
        return None
    w.n = n if n < 30 else 30
    w.work1 = ([0.0] * w.n, 0)
    if w.work1 is None:
        gsl_integration_romberg_free(w)
        gsl_error('unable to allocate previous row', 8)
        return None
    w.work2 = ([0.0] * w.n, 0)
    if w.work2 is None:
        gsl_integration_romberg_free(w)
        gsl_error('unable to allocate current row', 8)
        return None
    return w

def gsl_integration_romberg_free(w):
    pass

def gsl_integration_romberg(f, a, b, epsabs, epsrel, result, neval, w):
    if epsabs < 0.0:
        gsl_error('epsabs must be non-negative', 1)
        return 1
    elif epsrel < 0.0:
        gsl_error('epsrel must be non-negative', 1)
        return 1
    else:
        n = w.n
        Rp = (w.work1[0], w.work1[1])
        Rc = (w.work2[0], w.work2[1])
        h = 0.5 * (b - a)
        Rp[0][Rp[1]] = h * (f.function(a, f.params) + f.function(b, f.params))
        neval[0][neval[1]] = 2
        for i in range(1, n):
            sum = 0.0
            two_i = 1 << i & 18446744073709551615
            for j in range(1, two_i, 2):
                sum += f.function(a + j * h, f.params)
                neval[0][neval[1]] += 1
            Rc[0][Rc[1]] = sum * h + 0.5 * Rp[0][Rp[1]]
            four_j = 4.0
            for j in range(1, i + 1):
                Rc[0][Rc[1] + j] = _fdiv(four_j * Rc[0][Rc[1] + (j - 1)] - Rp[0][Rp[1] + (j - 1)], four_j - 1.0)
                four_j *= 4.0
            err = abs(Rc[0][Rc[1] + i] - Rp[0][Rp[1] + (i - 1)])
            if err < epsabs or err < epsrel * abs(Rc[0][Rc[1] + i]):
                result[0][result[1]] = Rc[0][Rc[1] + i]
                return 0
            Rtmp = Rp
            Rp = Rc
            Rc = Rtmp
            h *= 0.5
        result[0][result[1]] = Rp[0][Rp[1] + (n - 1)]
        return 11
from .._err import gsl_error
