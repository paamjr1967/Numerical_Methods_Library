"""Translated from poly/zsolve.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007 Brian Gough
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _sqrt

def set_companion_matrix(a, nc, m):
    a_b, a_o = a or _N
    m_b, m_o = m or _N
    for i in range(nc):
        for j in range(nc):
            m_b[m_o + (i * nc + j)] = 0.0
    for i in range(1, nc):
        m_b[m_o + (i * nc + (i - 1))] = 1.0
    for i in range(nc):
        m_b[m_o + (i * nc + (nc - 1))] = _fdiv(-a_b[a_o + i], a_b[a_o + nc])

def balance_companion_matrix(m, nc):
    m_b, m_o = m or _N
    not_converged = 1
    row_norm = 0.0
    col_norm = 0.0
    while not_converged:
        not_converged = 0
        for i in range(nc):
            if i != nc - 1 & 18446744073709551615:
                col_norm = abs(m_b[m_o + ((i + 1) * nc + i)])
            else:
                col_norm = 0.0
                for j in range(nc - 1 & 18446744073709551615):
                    col_norm += abs(m_b[m_o + (j * nc + (nc - 1))])
            if i == 0:
                row_norm = abs(m_b[m_o + (0 * nc + (nc - 1))])
            elif i == nc - 1 & 18446744073709551615:
                row_norm = abs(m_b[m_o + (i * nc + (i - 1))])
            else:
                row_norm = abs(m_b[m_o + (i * nc + (i - 1))]) + abs(m_b[m_o + (i * nc + (nc - 1))])
            if col_norm == 0.0 or row_norm == 0.0:
                continue
            g = row_norm / 2.0
            f = 1.0
            s = col_norm + row_norm
            while col_norm < g:
                f *= 2.0
                col_norm *= 4.0
            g = row_norm * 2.0
            while col_norm > g:
                f = f / 2.0
                col_norm = col_norm / 4.0
            if row_norm + col_norm < 0.95 * s * f:
                not_converged = 1
                g = 1.0 / f if f else _fdiv(1.0, f)
                if i == 0:
                    m_b[m_o + (0 * nc + (nc - 1))] *= g
                else:
                    m_b[m_o + (i * nc + (i - 1))] *= g
                    m_b[m_o + (i * nc + (nc - 1))] *= g
                if i == nc - 1 & 18446744073709551615:
                    for j in range(nc):
                        m_b[m_o + (j * nc + i)] *= f
                else:
                    m_b[m_o + ((i + 1) * nc + i)] *= f

class _Goto_next_iteration(Exception):
    pass

class _Goto_next_root(Exception):
    pass

def qr_companion(h, nc, zroot):
    h_b, h_o = h or _N
    _pc1 = 0
    while True:
        try:
            if _pc1 == 0:
                t = 0.0
                p = 0.0
                q = 0.0
                r = 0.0
                n = nc
            if _pc1 <= 1:
                if n == 0:
                    return 0
                iterations = 0
            if _pc1 <= 2:
                e = n
                while e >= 2:
                    a1 = abs(h_b[h_o + ((e - 1) * nc + (e - 1 - 1))])
                    a2 = abs(h_b[h_o + ((e - 1 - 1) * nc + (e - 1 - 1))])
                    a3 = abs(h_b[h_o + ((e - 1) * nc + (e - 1))])
                    if a1 <= 2.220446049250313e-16 * (a2 + a3):
                        break
                    e = e - 1 & 18446744073709551615
                x = h_b[h_o + ((n - 1) * nc + (n - 1))]
                if e == n:
                    zroot[0][zroot[1] + 2 * (n - 1)] = x + t
                    zroot[0][zroot[1] + (2 * (n - 1) + 1)] = 0.0
                    n = n - 1 & 18446744073709551615
                    raise _Goto_next_root
                y = h_b[h_o + ((n - 1 - 1) * nc + (n - 1 - 1))]
                w = h_b[h_o + ((n - 1 - 1) * nc + (n - 1))] * h_b[h_o + ((n - 1) * nc + (n - 1 - 1))]
                if e == n - 1 & 18446744073709551615:
                    p = (y - x) / 2.0
                    q = p * p + w
                    y = _sqrt(abs(q))
                    x += t
                    if q > 0.0:
                        if p < 0.0:
                            y = -y
                        y += p
                        zroot[0][zroot[1] + 2 * (n - 1)] = x - (w / y if y else _fdiv(w, y))
                        zroot[0][zroot[1] + (2 * (n - 1) + 1)] = 0.0
                        zroot[0][zroot[1] + 2 * (n - 2)] = x + y
                        zroot[0][zroot[1] + (2 * (n - 2) + 1)] = 0.0
                    else:
                        zroot[0][zroot[1] + 2 * (n - 1)] = x + p
                        zroot[0][zroot[1] + (2 * (n - 1) + 1)] = -y
                        zroot[0][zroot[1] + 2 * (n - 2)] = x + p
                        zroot[0][zroot[1] + (2 * (n - 2) + 1)] = y
                    n = n - 2 & 18446744073709551615
                    raise _Goto_next_root
                if iterations == 120:
                    return -1
                if iterations % 10 == 0 and iterations > 0:
                    t += x
                    for i in range(1, n + 1):
                        h_b[h_o + ((i - 1) * nc + (i - 1))] -= x
                    s = abs(h_b[h_o + ((n - 1) * nc + (n - 1 - 1))]) + abs(h_b[h_o + ((n - 1 - 1) * nc + (n - 2 - 1))])
                    y = 0.75 * s
                    x = y
                    w = -0.4375 * s * s
                iterations += 1
                m = n - 2 & 18446744073709551615
                while m >= e:
                    z = h_b[h_o + ((m - 1) * nc + (m - 1))]
                    r = x - z
                    s = y - z
                    p = h_b[h_o + ((m - 1) * nc + (m + 1 - 1))] + _fdiv(r * s - w, h_b[h_o + ((m + 1 - 1) * nc + (m - 1))])
                    q = h_b[h_o + ((m + 1 - 1) * nc + (m + 1 - 1))] - z - r - s
                    r = h_b[h_o + ((m + 2 - 1) * nc + (m + 1 - 1))]
                    s = abs(p) + abs(q) + abs(r)
                    p = p / s if s else _fdiv(p, s)
                    q = q / s if s else _fdiv(q, s)
                    r = r / s if s else _fdiv(r, s)
                    if m == e:
                        break
                    a1 = abs(h_b[h_o + ((m - 1) * nc + (m - 1 - 1))])
                    a2 = abs(h_b[h_o + ((m - 1 - 1) * nc + (m - 1 - 1))])
                    a3 = abs(h_b[h_o + ((m + 1 - 1) * nc + (m + 1 - 1))])
                    if a1 * (abs(q) + abs(r)) <= 2.220446049250313e-16 * abs(p) * (a2 + a3):
                        break
                    m = m - 1 & 18446744073709551615
                for i in range(m + 2, n + 1):
                    h_b[h_o + ((i - 1) * nc + (i - 2 - 1))] = 0.0
                for i in range(m + 3, n + 1):
                    h_b[h_o + ((i - 1) * nc + (i - 3 - 1))] = 0.0
                for k in range(m, (n - 1 & 18446744073709551615) + 1):
                    notlast = k != n - 1 & 18446744073709551615
                    if k != m:
                        p = h_b[h_o + ((k - 1) * nc + (k - 1 - 1))]
                        q = h_b[h_o + ((k + 1 - 1) * nc + (k - 1 - 1))]
                        r = h_b[h_o + ((k + 2 - 1) * nc + (k - 1 - 1))] if notlast else 0.0
                        x = abs(p) + abs(q) + abs(r)
                        if x == 0.0:
                            continue
                        p = p / x if x else _fdiv(p, x)
                        q = q / x if x else _fdiv(q, x)
                        r = r / x if x else _fdiv(r, x)
                    s = _sqrt(p * p + q * q + r * r)
                    if p < 0.0:
                        s = -s
                    if k != m:
                        h_b[h_o + ((k - 1) * nc + (k - 1 - 1))] = -s * x
                    elif e != m:
                        h_b[h_o + ((k - 1) * nc + (k - 1 - 1))] *= -1.0
                    p += s
                    x = p / s if s else _fdiv(p, s)
                    y = q / s if s else _fdiv(q, s)
                    z = r / s if s else _fdiv(r, s)
                    q = q / p if p else _fdiv(q, p)
                    r = r / p if p else _fdiv(r, p)
                    for j in range(k, n + 1):
                        p = h_b[h_o + ((k - 1) * nc + (j - 1))] + q * h_b[h_o + ((k + 1 - 1) * nc + (j - 1))]
                        if notlast:
                            p += r * h_b[h_o + ((k + 2 - 1) * nc + (j - 1))]
                            h_b[h_o + ((k + 2 - 1) * nc + (j - 1))] -= p * z
                        h_b[h_o + ((k + 1 - 1) * nc + (j - 1))] -= p * y
                        h_b[h_o + ((k - 1) * nc + (j - 1))] -= p * x
                    else:
                        j = max(k, n + 1)
                    j = k + 3 if k + 3 < n else n
                    for i in range(e, j + 1):
                        p = x * h_b[h_o + ((i - 1) * nc + (k - 1))] + y * h_b[h_o + ((i - 1) * nc + (k + 1 - 1))]
                        if notlast:
                            p += z * h_b[h_o + ((i - 1) * nc + (k + 2 - 1))]
                            h_b[h_o + ((i - 1) * nc + (k + 2 - 1))] -= p * r
                        h_b[h_o + ((i - 1) * nc + (k + 1 - 1))] -= p * q
                        h_b[h_o + ((i - 1) * nc + (k - 1))] -= p
                raise _Goto_next_iteration
            break
        except _Goto_next_root:
            _pc1 = 1
        except _Goto_next_iteration:
            _pc1 = 2

def gsl_poly_complex_solve(a, n, w, z):
    if n == 0:
        gsl_error('number of terms must be a positive integer', 4)
        return 4
    if n == 1:
        gsl_error('cannot solve for only one term', 4)
        return 4
    if a[0][a[1] + (n - 1)] == 0.0:
        gsl_error('leading term of polynomial must be non-zero', 4)
        return 4
    if w.nc != n - 1 & 18446744073709551615:
        gsl_error('size of workspace does not match polynomial', 4)
        return 4
    m = w.matrix
    set_companion_matrix(a, n - 1 & 18446744073709551615, m)
    balance_companion_matrix(m, n - 1 & 18446744073709551615)
    status = qr_companion(m, n - 1 & 18446744073709551615, z)
    if status:
        gsl_error('root solving qr method failed to converge', 5)
        return 5
    return 0
from .._err import gsl_error
