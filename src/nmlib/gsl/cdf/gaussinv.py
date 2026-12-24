"""Translated from cdf/gaussinv.c of the GNU Scientific Library 2.9.
Copyright (C) 2002 Przemyslaw Sliwa and Jason H. Stover.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _inf, _log, _sqrt
_small_a = [3.3871328727963665, 133.14166789178438, 1971.5909503065513, 13731.69376550946, 45921.95393154987, 67265.7709270087, 33430.57558358813, 2509.0809287301227]
_small_b = [1.0, 42.31333070160091, 687.1870074920579, 5394.196021424751, 21213.794301586597, 39307.89580009271, 28729.085735721943, 5226.495278852854]
_intermediate_a = [1.4234371107496835, 4.630337846156546, 5.769497221460691, 3.6478483247632045, 1.2704582524523684, 0.2417807251774506, 0.022723844989269184, 0.0007745450142783414]
_intermediate_b = [1.0, 2.053191626637759, 1.6763848301838038, 0.6897673349851, 0.14810397642748008, 0.015198666563616457, 0.0005475938084995345, 1.0507500716444169e-09]
_tail_a = [6.657904643501103, 5.463784911164114, 1.7848265399172913, 0.29656057182850487, 0.026532189526576124, 0.0012426609473880784, 2.7115555687434876e-05, 2.0103343992922881e-07]
_tail_b = [1.0, 0.599832206555888, 0.1369298809227358, 0.014875361290850615, 0.0007868691311456133, 1.8463183175100548e-05, 1.421511758316446e-07, 2.0442631033899397e-15]

def rat_eval(a, na, b, nb, x):
    a_b, a_o = a or _N
    b_b, b_o = b or _N
    u = a_b[a_o + (na - 1)]
    for i in range(na - 1 & 18446744073709551615, 0, -1):
        u = x * u + a_b[a_o + (i - 1)]
    v = b_b[b_o + (nb - 1)]
    for j in range(nb - 1 & 18446744073709551615, 0, -1):
        v = x * v + b_b[b_o + (j - 1)]
    r = u / v if v else _fdiv(u, v)
    return r

def small(q):
    r = 0.180625 - q * q
    x = q * rat_eval((_small_a, 0), 8, (_small_b, 0), 8, r)
    return x

def intermediate(r):
    x = rat_eval((_intermediate_a, 0), 8, (_intermediate_b, 0), 8, r - 1.6)
    return x

def tail(r):
    x = rat_eval((_tail_a, 0), 8, (_tail_b, 0), 8, r - 5.0)
    return x

def gsl_cdf_ugaussian_Pinv(P):
    dP = P - 0.5
    if P == 1.0:
        return _inf
    elif P == 0.0:
        return -_inf
    if abs(dP) <= 0.425:
        x = small(dP)
        return x
    pp = P if P < 0.5 else 1.0 - P
    r = _sqrt(-_log(pp))
    if r <= 5.0:
        x = intermediate(r)
    else:
        x = tail(r)
    if P < 0.5:
        return -x
    else:
        return x

def gsl_cdf_ugaussian_Qinv(Q):
    dQ = Q - 0.5
    if Q == 1.0:
        return -_inf
    elif Q == 0.0:
        return _inf
    if abs(dQ) <= 0.425:
        x = small(dQ)
        return -x
    pp = Q if Q < 0.5 else 1.0 - Q
    r = _sqrt(-_log(pp))
    if r <= 5.0:
        x = intermediate(r)
    else:
        x = tail(r)
    if Q < 0.5:
        return x
    else:
        return -x

def gsl_cdf_gaussian_Pinv(P, sigma):
    return sigma * gsl_cdf_ugaussian_Pinv(P)

def gsl_cdf_gaussian_Qinv(Q, sigma):
    return sigma * gsl_cdf_ugaussian_Qinv(Q)
