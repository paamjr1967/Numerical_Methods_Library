"""Translated from cblas/drotg.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv, _sqrt

def cblas_drotg(a, b, c, s):
    roe = a[0][a[1]] if abs(a[0][a[1]]) > abs(b[0][b[1]]) else b[0][b[1]]
    scale = abs(a[0][a[1]]) + abs(b[0][b[1]])
    if scale != 0.0:
        aos = a[0][a[1]] / scale if scale else _fdiv(a[0][a[1]], scale)
        bos = b[0][b[1]] / scale if scale else _fdiv(b[0][b[1]], scale)
        r = scale * _sqrt(aos * aos + bos * bos)
        r = (1 if roe >= 0.0 else -1) * r
        c[0][c[1]] = a[0][a[1]] / r if r else _fdiv(a[0][a[1]], r)
        s[0][s[1]] = b[0][b[1]] / r if r else _fdiv(b[0][b[1]], r)
        z = 1.0
        if abs(a[0][a[1]]) > abs(b[0][b[1]]):
            z = s[0][s[1]]
        if abs(b[0][b[1]]) >= abs(a[0][a[1]]) and c[0][c[1]] != 0.0:
            z = _fdiv(1.0, c[0][c[1]])
    else:
        c[0][c[1]] = 1.0
        s[0][s[1]] = 0.0
        r = 0.0
        z = 0.0
    a[0][a[1]] = r
    b[0][b[1]] = z
