"""Translated from histogram/pdf.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _int
from .._types import gsl_histogram_pdf

def find(n, range_, x, i):
    range__b, range__o = range_ or _N
    if x < range__b[range__o]:
        return -1
    if x >= range__b[range__o + n]:
        return 1
    u = _fdiv(x - range__b[range__o], range__b[range__o + n] - range__b[range__o])
    i_linear = _int(u * n)
    if x >= range__b[range__o + i_linear] and x < range__b[range__o + (i_linear + 1)]:
        i[0][i[1]] = i_linear
        return 0
    upper = n
    lower = 0
    while upper - lower & 18446744073709551615 > 1:
        mid = (upper + lower) // 2
        if x >= range__b[range__o + mid]:
            lower = mid
        else:
            upper = mid
    i[0][i[1]] = lower
    if x < range__b[range__o + lower] or x >= range__b[range__o + (lower + 1)]:
        gsl_error('x not found in range', 7)
        return 7
    return 0

def gsl_histogram_pdf_sample(p, r):
    i = [0]
    if r == 1.0:
        r = 0.0
    status = find(p.n, p.sum, r, (i, 0))
    if status:
        gsl_error('cannot find r in cumulative pdf', 1)
        return 0.0
    else:
        delta = _fdiv(r - p.sum[0][p.sum[1] + i[0]], p.sum[0][p.sum[1] + (i[0] + 1)] - p.sum[0][p.sum[1] + i[0]])
        x = p.range_[0][p.range_[1] + i[0]] + delta * (p.range_[0][p.range_[1] + (i[0] + 1)] - p.range_[0][p.range_[1] + i[0]])
        return x

def gsl_histogram_pdf_alloc(n):
    if n == 0:
        gsl_error('histogram pdf length n must be positive integer', 1)
        return None
    p = gsl_histogram_pdf()
    if p is None:
        gsl_error('failed to allocate space for histogram pdf struct', 8)
        return None
    p.range_ = ([0.0] * (n + 1), 0)
    if p.range_ is None:
        gsl_error('failed to allocate space for histogram pdf ranges', 8)
        return None
    p.sum = ([0.0] * (n + 1), 0)
    if p.sum is None:
        gsl_error('failed to allocate space for histogram pdf sums', 8)
        return None
    p.n = n
    return p

def gsl_histogram_pdf_init(p, h):
    n = p.n
    nonzero = 0
    if n != h.n:
        gsl_error('histogram length must match pdf length', 4)
        return 4
    for i in range(n):
        if h.bin[0][h.bin[1] + i] < 0.0:
            gsl_error('histogram bins must be non-negative to compute a probability distribution', 1)
            return 1
        elif h.bin[0][h.bin[1] + i] > 0.0:
            nonzero = 1
    if not nonzero:
        gsl_error('histogram bins must not all be zero to compute a probability distribution', 1)
        return 1
    for i in range(n + 1):
        p.range_[0][p.range_[1] + i] = h.range_[0][h.range_[1] + i]
    mean = 0.0
    sum = 0.0
    for i in range(n):
        mean += _fdiv(h.bin[0][h.bin[1] + i] - mean, float(i + 1))
    p.sum[0][p.sum[1]] = 0.0
    for i in range(n):
        sum += (h.bin[0][h.bin[1] + i] / mean if mean else _fdiv(h.bin[0][h.bin[1] + i], mean)) / n if n else _fdiv(h.bin[0][h.bin[1] + i] / mean if mean else _fdiv(h.bin[0][h.bin[1] + i], mean), n)
        p.sum[0][p.sum[1] + (i + 1)] = sum
    return 0

def gsl_histogram_pdf_free(p):
    if not p is not None:
        return
from .._err import gsl_error
