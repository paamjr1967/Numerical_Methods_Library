"""Translated from cblas/drotmg.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv

def cblas_drotmg(d1, d2, b1, b2, P):
    P_b, P_o = P or _N
    G = 4096.0
    G2 = G * G
    D1 = d1[0][d1[1]]
    D2 = d2[0][d2[1]]
    x = b1[0][b1[1]]
    y = b2
    if D1 < 0.0:
        P_b[P_o] = -1.0
        P_b[P_o + 1] = 0.0
        P_b[P_o + 2] = 0.0
        P_b[P_o + 3] = 0.0
        P_b[P_o + 4] = 0.0
        d1[0][d1[1]] = 0.0
        d2[0][d2[1]] = 0.0
        b1[0][b1[1]] = 0.0
        return
    if D2 * y == 0.0:
        P_b[P_o] = -2.0
        return
    c = abs(D1 * x * x)
    s = abs(D2 * y * y)
    if c > s:
        P_b[P_o] = 0.0
        h11 = 1.0
        h12 = _fdiv(D2 * y, D1 * x)
        h21 = -y / x if x else _fdiv(-y, x)
        h22 = 1.0
        u = 1.0 - h21 * h12
        if u <= 0.0:
            P_b[P_o] = -1.0
            P_b[P_o + 1] = 0.0
            P_b[P_o + 2] = 0.0
            P_b[P_o + 3] = 0.0
            P_b[P_o + 4] = 0.0
            d1[0][d1[1]] = 0.0
            d2[0][d2[1]] = 0.0
            b1[0][b1[1]] = 0.0
            return
        D1 = D1 / u if u else _fdiv(D1, u)
        D2 = D2 / u if u else _fdiv(D2, u)
        x *= u
    else:
        if D2 * y * y < 0.0:
            P_b[P_o] = -1.0
            P_b[P_o + 1] = 0.0
            P_b[P_o + 2] = 0.0
            P_b[P_o + 3] = 0.0
            P_b[P_o + 4] = 0.0
            d1[0][d1[1]] = 0.0
            d2[0][d2[1]] = 0.0
            b1[0][b1[1]] = 0.0
            return
        P_b[P_o] = 1.0
        h11 = _fdiv(D1 * x, D2 * y)
        h12 = 1.0
        h21 = -1.0
        h22 = x / y if y else _fdiv(x, y)
        u = 1.0 + h11 * h22
        D1 = D1 / u if u else _fdiv(D1, u)
        D2 = D2 / u if u else _fdiv(D2, u)
        tmp = D2
        D2 = D1
        D1 = tmp
        x = y * u
    while D1 <= (1.0 / G2 if G2 else _fdiv(1.0, G2)) and D1 != 0.0:
        P_b[P_o] = -1.0
        D1 *= G2
        x = x / G if G else _fdiv(x, G)
        h11 = h11 / G if G else _fdiv(h11, G)
        h12 = h12 / G if G else _fdiv(h12, G)
    while D1 >= G2:
        P_b[P_o] = -1.0
        D1 = D1 / G2 if G2 else _fdiv(D1, G2)
        x *= G
        h11 *= G
        h12 *= G
    while abs(D2) <= (1.0 / G2 if G2 else _fdiv(1.0, G2)) and D2 != 0.0:
        P_b[P_o] = -1.0
        D2 *= G2
        h21 = h21 / G if G else _fdiv(h21, G)
        h22 = h22 / G if G else _fdiv(h22, G)
    while abs(D2) >= G2:
        P_b[P_o] = -1.0
        D2 = D2 / G2 if G2 else _fdiv(D2, G2)
        h21 *= G
        h22 *= G
    d1[0][d1[1]] = D1
    d2[0][d2[1]] = D2
    b1[0][b1[1]] = x
    if P_b[P_o] == -1.0:
        P_b[P_o + 1] = h11
        P_b[P_o + 2] = h21
        P_b[P_o + 3] = h12
        P_b[P_o + 4] = h22
    elif P_b[P_o] == 0.0:
        P_b[P_o + 2] = h21
        P_b[P_o + 3] = h12
    elif P_b[P_o] == 1.0:
        P_b[P_o + 1] = h11
        P_b[P_o + 4] = h22
