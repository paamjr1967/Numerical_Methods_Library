"""quartic_roots

(C) Copyright Nick Thompson 2021.

Translated from boost/math/tools/quartic_roots.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *

def comparator(r1, r2):
    if _isnan(r1):
        return False
    if _isnan(r2):
        return True
    return r1 < r2
def polish_and_sort(a, b, c, d, e, roots):
    _t1 = roots
    for _t2 in range(len(_t1)):
        r = (_t1, _t2)
        df = _fma(4.0 * a, r[0][r[1]], 3.0 * b)
        df = _fma(df, r[0][r[1]], 2.0 * c)
        df = _fma(df, r[0][r[1]], d)
        d2f = _fma(12.0 * a, r[0][r[1]], 6.0 * b)
        d2f = _fma(d2f, r[0][r[1]], 2.0 * c)
        f = _fma(a, r[0][r[1]], b)
        f = _fma(f, r[0][r[1]], c)
        f = _fma(f, r[0][r[1]], d)
        f = _fma(f, r[0][r[1]], e)
        denom = 2.0 * df * df - f * d2f
        if abs(denom) > 2.2250738585072014e-308:
            r[0][r[1]] -= _div(2.0 * f * df, denom)
    _sort((roots, 0), (roots, len(roots)), comparator)
    return _cp(roots)
def quartic_roots(a, b, c, d, e):
    nan_ = _nan
    roots = [nan_, nan_, nan_, nan_]
    if abs(a) <= 2.2250738585072014e-308:
        cbrts = cubic_roots(b, c, d, e)
        roots[0] = cbrts[0]
        roots[1] = cbrts[1]
        roots[2] = cbrts[2]
        if ((b == 0.0 and c == 0.0) and d == 0.0) and e == 0.0:
            roots[3] = 0.0
        return polish_and_sort(a, b, c, d, e, roots)
    if abs(e) <= 2.2250738585072014e-308:
        v = cubic_roots(a, b, c, d)
        roots[0] = v[0]
        roots[1] = v[1]
        roots[2] = v[2]
        roots[3] = 0.0
        return polish_and_sort(a, b, c, d, e, roots)
    A = _div(b, a)
    B = _div(c, a)
    C = _div(d, a)
    D = _div(e, a)
    Asq = A * A
    p = B - (3.0 * Asq)/8.0
    q = C - (A * B)/2.0 + (Asq * A)/8.0
    r = D - (A * C)/4.0 + (Asq * B)/16.0 - (3.0 * Asq * Asq)/256.0
    if abs(r) <= 2.2250738585072014e-308:
        _tup = cubic_roots(1.0, 0.0, p, q)
        r1 = _tup[0]
        r2 = _tup[1]
        r3 = _tup[2]
        r1 -= A/4.0
        r2 -= A/4.0
        r3 -= A/4.0
        roots[0] = r1
        roots[1] = r2
        roots[2] = r3
        roots[3] = (-A)/4.0
        return polish_and_sort(a, b, c, d, e, roots)
    if abs(q) <= 2.2250738585072014e-308:
        _tup2 = quadratic_roots(1.0, p, r)
        r1_2 = _tup2[0]
        r2_2 = _tup2[1]
        if r1_2 >= 0.0:
            rtr = _sqrt(r1_2)
            roots[0] = rtr - A/4.0
            roots[1] = -rtr - A/4.0
        if r2_2 >= 0.0:
            rtr2 = _sqrt(r2_2)
            roots[2] = rtr2 - A/4.0
            roots[3] = -rtr2 - A/4.0
        return polish_and_sort(a, b, c, d, e, roots)
    z_roots = cubic_roots(1.0, 2.0 * p, p * p - 4.0 * r, -q * q)
    largest_root = -1.7976931348623157e+308
    for z in z_roots:
        if z > largest_root:
            largest_root = z
    if largest_root <= 0.0:
        return roots
    s = _sqrt(largest_root)
    v2 = (p + largest_root + _div(q, s))/2.0
    u = v2 - _div(q, s)
    _tup3 = quadratic_roots(1.0, s, u)
    root0 = _tup3[0]
    root1 = _tup3[1]
    _tup4 = quadratic_roots(1.0, -s, v2)
    root2 = _tup4[0]
    root3 = _tup4[1]
    roots[0] = root0
    roots[1] = root1
    roots[2] = root2
    roots[3] = root3
    _t1 = roots
    for _t2 in range(len(_t1)):
        r4 = (_t1, _t2)
        r4[0][r4[1]] -= A/4.0
    return polish_and_sort(a, b, c, d, e, roots)

# names of other modules; imported last because the modules refer to each other
from ..tools.cubic_roots import cubic_roots
from ..tools.roots import quadratic_roots
