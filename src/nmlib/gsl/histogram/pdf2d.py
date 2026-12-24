"""Translated from histogram/pdf2d.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _int
from .._types import gsl_histogram2d_pdf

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

def gsl_histogram2d_pdf_sample(p, r1, r2, x, y):
    k = [0]
    if r2 == 1.0:
        r2 = 0.0
    if r1 == 1.0:
        r1 = 0.0
    status = find(p.nx * p.ny, p.sum, r1, (k, 0))
    if status:
        gsl_error('cannot find r1 in cumulative pdf', 1)
        return 1
    else:
        i = k[0] // p.ny
        j = k[0] - i * p.ny & 18446744073709551615
        delta = _fdiv(r1 - p.sum[0][p.sum[1] + k[0]], p.sum[0][p.sum[1] + (k[0] + 1)] - p.sum[0][p.sum[1] + k[0]])
        x[0][x[1]] = p.xrange[0][p.xrange[1] + i] + delta * (p.xrange[0][p.xrange[1] + (i + 1)] - p.xrange[0][p.xrange[1] + i])
        y[0][y[1]] = p.yrange[0][p.yrange[1] + j] + r2 * (p.yrange[0][p.yrange[1] + (j + 1)] - p.yrange[0][p.yrange[1] + j])
        return 0

def gsl_histogram2d_pdf_alloc(nx, ny):
    n = nx * ny
    if n == 0:
        gsl_error('histogram2d pdf length n must be positive integer', 1)
        return None
    p = gsl_histogram2d_pdf()
    if p is None:
        gsl_error('failed to allocate space for histogram2d pdf struct', 8)
        return None
    p.xrange = ([0.0] * (nx + 1), 0)
    if p.xrange is None:
        gsl_error('failed to allocate space for histogram2d pdf xranges', 8)
        return None
    p.yrange = ([0.0] * (ny + 1), 0)
    if p.yrange is None:
        gsl_error('failed to allocate space for histogram2d pdf yranges', 8)
        return None
    p.sum = ([0.0] * (n + 1), 0)
    if p.sum is None:
        gsl_error('failed to allocate space for histogram2d pdf sums', 8)
        return None
    p.nx = nx
    p.ny = ny
    return p

def gsl_histogram2d_pdf_init(p, h):
    nx = p.nx
    ny = p.ny
    n = nx * ny
    nonzero = 0
    if nx != h.nx or ny != h.ny:
        gsl_error('histogram2d size must match pdf size', 1)
        return 1
    for i in range(n):
        if h.bin[0][h.bin[1] + i] < 0.0:
            gsl_error('histogram bins must be non-negative to compute a probability distribution', 1)
            return 1
        elif h.bin[0][h.bin[1] + i] > 0.0:
            nonzero = 1
    if not nonzero:
        gsl_error('histogram bins must not all be zero to compute a probability distribution', 1)
        return 1
    for i in range(nx + 1):
        p.xrange[0][p.xrange[1] + i] = h.xrange[0][h.xrange[1] + i]
    for i in range(ny + 1):
        p.yrange[0][p.yrange[1] + i] = h.yrange[0][h.yrange[1] + i]
    mean = 0.0
    sum = 0.0
    for i in range(n):
        mean += _fdiv(h.bin[0][h.bin[1] + i] - mean, float(i + 1))
    p.sum[0][p.sum[1]] = 0.0
    for i in range(n):
        sum += (h.bin[0][h.bin[1] + i] / mean if mean else _fdiv(h.bin[0][h.bin[1] + i], mean)) / n if n else _fdiv(h.bin[0][h.bin[1] + i] / mean if mean else _fdiv(h.bin[0][h.bin[1] + i], mean), n)
        p.sum[0][p.sum[1] + (i + 1)] = sum
    return 0

def gsl_histogram2d_pdf_free(p):
    if not p is not None:
        return
from .._err import gsl_error
