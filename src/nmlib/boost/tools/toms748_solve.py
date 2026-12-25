"""toms748_solve

(C) Copyright John Maddock 2006.
(C) Copyright Matt Borland 2024.

Translated from boost/math/tools/toms748_solve.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _sign

class eps_tolerance():
    def __init__(self, bits):
        self.eps = 0.0
        self.eps = max(_ldexp(1.0, _s32((1 - bits) & 0xffffffff)), 8.881784197001252e-16)
    def __call__(self, a, b):
        return abs(a - b) <= self.eps * min(abs(a), abs(b))
class equal_ceil():
    def __init__(self):
        pass
    def __call__(self, a, b):
        return _ceil(a) == _ceil(b) or abs(_div(b - a, b)) < 4.440892098500626e-16
def bracket(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_2(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_3(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_4(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_5(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_6(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_7(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_8(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_9(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_10(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_11(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def bracket_12(f, a, b, c, fa, fb, d, fd):
    tol = 4.440892098500626e-16
    if b[0][b[1]] - a[0][a[1]] < 2.0 * tol * a[0][a[1]]:
        c = a[0][a[1]] + (b[0][b[1]] - a[0][a[1]])/2.0
    elif c <= a[0][a[1]] + abs(a[0][a[1]]) * tol:
        c = a[0][a[1]] + abs(a[0][a[1]]) * tol
    elif c >= b[0][b[1]] - abs(b[0][b[1]]) * tol:
        c = b[0][b[1]] - abs(b[0][b[1]]) * tol
    fc = f(c)
    if fc == 0.0:
        a[0][a[1]] = c
        fa[0][fa[1]] = 0.0
        d[0][d[1]] = 0.0
        fd[0][fd[1]] = 0.0
        return
    if _sign(fa[0][fa[1]]) * _sign(fc) < 0:
        d[0][d[1]] = b[0][b[1]]
        fd[0][fd[1]] = fb[0][fb[1]]
        b[0][b[1]] = c
        fb[0][fb[1]] = fc
    else:
        d[0][d[1]] = a[0][a[1]]
        fd[0][fd[1]] = fa[0][fa[1]]
        a[0][a[1]] = c
        fa[0][fa[1]] = fc
def safe_div(num, denom, r):
    if abs(denom) < 1.0:
        if abs(denom * 1.7976931348623157e+308) <= abs(num):
            return r
    return _div(num, denom)
def secant_interpolate(a, b, fa, fb):
    tol = 1.1102230246251565e-15
    c = a - _div(fa, fb - fa) * (b - a)
    if c <= a + abs(a) * tol or c >= b - abs(b) * tol:
        return (a + b)/2.0
    return c
def quadratic_interpolate(a, b, d, fa, fb, fd, count):
    B = safe_div(fb - fa, b - a, 1.7976931348623157e+308)
    A = safe_div(fd - fb, d - b, 1.7976931348623157e+308)
    A = safe_div(A - B, d - a, 0.0)
    if A == 0.0:
        return secant_interpolate(a, b, fa, fb)
    c = 0.0
    if _sign(A) * _sign(fa) > 0:
        c = a
    else:
        c = b
    for i in range(1, count + 1):
        c -= safe_div(fa + (B + A * (c - b)) * (c - a), B + A * (2.0 * c - a - b), 1.0 + c - a)
    if c <= a or c >= b:
        c = secant_interpolate(a, b, fa, fb)
    return c
def cubic_interpolate(a, b, d, e, fa, fb, fd, fe):
    q11 = _div((d - e) * fd, fe - fd)
    q21 = _div((b - d) * fb, fd - fb)
    q31 = _div((a - b) * fa, fb - fa)
    d21 = _div((b - d) * fd, fd - fb)
    d31 = _div((a - b) * fb, fb - fa)
    q22 = _div((d21 - q11) * fb, fe - fb)
    q32 = _div((d31 - q21) * fa, fd - fa)
    d32 = _div((d31 - q21) * fd, fd - fa)
    q33 = _div((d32 - q22) * fa, fe - fa)
    c = q31 + q32 + q33 + a
    if c <= a or c >= b:
        c = quadratic_interpolate(a, b, d, fa, fb, fd, 3)
    return c
def toms748_solve(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket(f, (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_2(f, ax, bx, fax, fbx, tol, max_iter):
    function_v = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function_v, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function_v, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket(f, (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket(f, (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_3(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_2(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_2(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_2(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_2(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_2(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_2(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_4(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_3(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_3(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_3(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_3(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_3(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_3(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_5(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_4(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_4(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_4(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_4(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_4(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_4(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_6(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_5(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_5(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_5(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_5(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_5(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_5(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_7(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_6(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_6(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_6(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_6(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_6(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_6(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_8(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_7(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_7(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_7(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_7(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_7(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_7(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_9(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_8(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_8(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_8(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_8(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_8(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_8(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_10(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_9(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_9(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_9(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_9(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_9(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_9(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_11(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_10(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_10(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_10(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_10(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_10(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_10(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_12(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_11(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_11(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_11(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_11(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_11(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_11(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_13(f, ax, bx, fax, fbx, tol, max_iter):
    function = 'boost::math::tools::toms748_solve<%1%>'
    if max_iter[0][max_iter[1]] == 0:
        return [ax, bx]
    count = max_iter[0][max_iter[1]]
    a = [0.0]
    b = [0.0]
    fa = [0.0]
    fb = [0.0]
    c = 0.0
    u = 0.0
    fu = 0.0
    a0 = 0.0
    b0 = 0.0
    d = [0.0]
    fd = [0.0]
    e = 0.0
    fe = 0.0
    a[0] = ax
    b[0] = bx
    if a[0] >= b[0]:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b out of order: a=%1%', a[0]))
    fa[0] = fax
    fb[0] = fbx
    if (tol(a[0], b[0]) or fa[0] == 0.0) or fb[0] == 0.0:
        max_iter[0][max_iter[1]] = 0
        if fa[0] == 0.0:
            b[0] = a[0]
        elif fb[0] == 0.0:
            a[0] = b[0]
        return [a[0], b[0]]
    if _sign(fa[0]) * _sign(fb[0]) > 0:
        return pair_from_single(_raise_domain_error(function, 'Parameters a and b do not bracket the root: a=%1%', a[0]))
    fe = e = _wr((fd, 0), 100000.0)
    if fa[0] != 0.0:
        c = secant_interpolate(a[0], b[0], fa[0], fb[0])
        bracket_12(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
        if (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
            e = d[0]
            fe = fd[0]
            bracket_12(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
            count = (count - 1) & 0xffffffffffffffff
    while (count != 0 and fa[0] != 0.0) and not tol(a[0], b[0]):
        a0 = a[0]
        b0 = b[0]
        min_diff = 7.120236347223045e-307
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 2)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        e = d[0]
        fe = fd[0]
        bracket_12(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        prof = ((((abs(fa[0] - fb[0]) < min_diff or abs(fa[0] - fd[0]) < min_diff) or abs(fa[0] - fe) < min_diff) or abs(fb[0] - fd[0]) < min_diff) or abs(fb[0] - fe) < min_diff) or abs(fd[0] - fe) < min_diff
        if prof:
            c = quadratic_interpolate(a[0], b[0], d[0], fa[0], fb[0], fd[0], 3)
        else:
            c = cubic_interpolate(a[0], b[0], d[0], e, fa[0], fb[0], fd[0], fe)
        bracket_12(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if abs(fa[0]) < abs(fb[0]):
            u = a[0]
            fu = fa[0]
        else:
            u = b[0]
            fu = fb[0]
        c = u - 2.0 * _div(fu, fb[0] - fa[0]) * (b[0] - a[0])
        if abs(c - u) > (b[0] - a[0])/2.0:
            c = a[0] + (b[0] - a[0])/2.0
        e = d[0]
        fe = fd[0]
        bracket_12(_cp(f), (a, 0), (b, 0), c, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        if (0 == (count := (count - 1) & 0xffffffffffffffff) or fa[0] == 0.0) or tol(a[0], b[0]):
            break
        if b[0] - a[0] < 0.5 * (b0 - a0):
            continue
        e = d[0]
        fe = fd[0]
        bracket_12(_cp(f), (a, 0), (b, 0), a[0] + (b[0] - a[0])/2.0, (fa, 0), (fb, 0), (d, 0), (fd, 0))
        count = (count - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count) & 0xffffffffffffffff
    if fa[0] == 0.0:
        b[0] = a[0]
    elif fb[0] == 0.0:
        a[0] = b[0]
    return [a[0], b[0]]
def toms748_solve_14(f, ax, bx, tol, max_iter):
    if max_iter[0][max_iter[1]] <= 2:
        return [ax, bx]
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - 2) & 0xffffffffffffffff
    r = toms748_solve_2(f, ax, bx, f(ax), f(bx), _cp(tol), max_iter)
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 2
    return r
def toms748_solve_15(f, ax, bx, tol, max_iter):
    return toms748_solve_14(f, ax, bx, _cp(tol), max_iter)
def bracket_and_solve_root(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve(f, b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_2(f, guess, factor, rising, tol, max_iter):
    function_v = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function_v, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function_v, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_2(f, b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_3(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_3(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_4(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_7(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_5(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_8(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_6(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_9(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_7(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_11(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_8(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_12(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_9(f, guess, factor, rising, tol, max_iter):
    function = 'boost::math::tools::bracket_and_solve_root<%1%>'
    a = guess
    b = a
    fa = f(a)
    fb = fa
    count = [(max_iter[0][max_iter[1]] - 1) & 0xffffffffffffffff]
    step = 32
    if int(fa < 0.0) == int(not rising if guess < 0.0 else rising):
        while _sign(fb) == _sign(fa):
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', b))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            a = b
            fa = fb
            b *= factor
            fb = f(b)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    else:
        while _sign(fb) == _sign(fa):
            if abs(a) < 2.2250738585072014e-308:
                max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
                max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
                return [0.0, a] if a > 0.0 else [a, 0.0]
            if count[0] == 0:
                return pair_from_single(_raise_evaluation_error(function, 'Unable to bracket root, last nearest value was %1%', a))
            if ((max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff) % (step & 0xffffffff) == 0:
                factor *= 2.0
                if step > 1:
                    step = _idiv(step, 2)
            b = a
            fb = fa
            a = _div(a, factor)
            fa = f(a)
            count[0] = (count[0] - 1) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = (max_iter[0][max_iter[1]] - count[0]) & 0xffffffffffffffff
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + 1
    r = toms748_solve_13(_cp(f), b if a < 0.0 else a, a if a < 0.0 else b, fb if a < 0.0 else fa, fa if a < 0.0 else fb, _cp(tol), (count, 0))
    max_iter[0][max_iter[1]] = max_iter[0][max_iter[1]] + count[0]
    return r
def bracket_and_solve_root_10(f, guess, factor, rising, tol, max_iter):
    return bracket_and_solve_root_2(f, guess, factor, rising, _cp(tol), max_iter)

# names of other modules; imported last because the modules refer to each other
from ..policies.error_handling import pair_from_single
