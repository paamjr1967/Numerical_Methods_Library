"""cubic_roots

(C) Copyright Nick Thompson 2021.

Translated from boost/math/tools/cubic_roots.hpp of Boost 1.93.0.
Distributed under the Boost Software License, Version 1.0; see LICENSE_1_0.txt in the folder boost."""

from .._rt import *
from .._own import _isnan

def roots_less(lhs, rhs):
    if _isnan(lhs):
        return False
    if _isnan(rhs):
        return True
    return lhs < rhs
def cubic_roots(a, b, c, d):
    roots = [_nan, _nan, _nan]
    if a == 0.0:
        if b == 0.0:
            if c == 0.0:
                if d != 0.0:
                    return roots
                roots[0] = 0.0
                roots[1] = 0.0
                roots[2] = 0.0
                return roots
            roots[0] = _div(-d, c)
            return roots
        _tup = quadratic_roots(b, c, d)
        x0 = _tup[0]
        x1 = _tup[1]
        roots[0] = x0
        roots[1] = x1
        return roots
    if d == 0.0:
        _tup2 = quadratic_roots(a, b, c)
        x0_2 = _tup2[0]
        x1_2 = _tup2[1]
        roots[0] = x0_2
        roots[1] = x1_2
        roots[2] = 0.0
        _sort((roots, 0), (roots, len(roots)), roots_less)
        return roots
    p = _div(b, a)
    q = _div(c, a)
    r = _div(d, a)
    Q = (p * p - 3.0 * q)/9.0
    R = (2.0 * p * p * p - 9.0 * p * q + 27.0 * r)/54.0
    if R * R < Q * Q * Q:
        rtQ = _sqrt(Q)
        theta = _acos(_div(R, Q * rtQ))/3.0
        st = _sin(theta)
        ct = _cos(theta)
        roots[0] = -2.0 * rtQ * ct - p/3.0
        roots[1] = -rtQ * (-ct + _sqrt(3.0) * st) - p/3.0
        roots[2] = rtQ * (ct + _sqrt(3.0) * st) - p/3.0
    else:
        arg = R * R - Q * Q * Q
        A = float(-1 if R >= 0.0 else 1) * _cbrt(abs(R) + _sqrt(arg))
        B = 0.0
        if A != 0.0:
            B = _div(Q, A)
        roots[0] = A + B - p/3.0
        if A == B or arg == 0.0:
            roots[1] = -A - p/3.0
            roots[2] = -A - p/3.0
    _t1 = roots
    for _t2 in range(len(_t1)):
        r2 = (_t1, _t2)
        f = _fma(a, r2[0][r2[1]], b)
        f = _fma(f, r2[0][r2[1]], c)
        f = _fma(f, r2[0][r2[1]], d)
        df = _fma(3.0 * a, r2[0][r2[1]], 2.0 * b)
        df = _fma(df, r2[0][r2[1]], c)
        if df != 0.0:
            d2f = _fma(6.0 * a, r2[0][r2[1]], 2.0 * b)
            denom = 2.0 * df * df - f * d2f
            if denom != 0.0:
                r2[0][r2[1]] -= _div(2.0 * f * df, denom)
            else:
                r2[0][r2[1]] -= _div(f, df)
    _sort((roots, 0), (roots, len(roots)), roots_less)
    return roots
def cubic_root_condition_number(a, b, c, d, root):
    if root == 0.0:
        return _inf
    numerator = _fma(abs(a), abs(root), abs(b))
    numerator = _fma(numerator, abs(root), abs(c))
    numerator = _fma(numerator, abs(root), abs(d))
    denominator = _fma(3.0 * a, root, 2.0 * b)
    denominator = _fma(denominator, root, c)
    if denominator == 0.0:
        return _inf
    denominator *= root
    return _div(numerator, abs(denominator))

# names of other modules; imported last because the modules refer to each other
from ..tools.roots import quadratic_roots
