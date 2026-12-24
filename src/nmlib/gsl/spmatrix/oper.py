"""Translated from spmatrix/oper.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _un

def gsl_spmatrix_complex_scale(m, x):
    xr = x[0]
    xi = x[1]
    for i in range(m.nz):
        mr = m.data[0][m.data[1] + 2 * i]
        mi = m.data[0][m.data[1] + (2 * i + 1)]
        m.data[0][m.data[1] + 2 * i] = mr * xr - mi * xi
        m.data[0][m.data[1] + (2 * i + 1)] = mi * xr + mr * xi
    return 0

def gsl_spmatrix_complex_scale_columns(m, x):
    if m.size2 != x.size:
        gsl_error('x vector length does not match matrix', 19)
        return 19
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        if m.sptype == 1:
            Ap = m.p
            Ap_b, Ap_o = Ap or _N
            for j in range(m.size2):
                xj = gsl_vector_complex_get(x, j)
                xr = xj[0]
                xi = xj[1]
                p = Ap_b[Ap_o + j]
                while p < Ap_b[Ap_o + (j + 1)]:
                    ar = Ad_b[Ad_o + 2 * p]
                    ai = Ad_b[Ad_o + (2 * p + 1)]
                    Ad_b[Ad_o + 2 * p] = ar * xr - ai * xi
                    Ad_b[Ad_o + (2 * p + 1)] = ai * xr + ar * xi
                    p += 1
        elif m.sptype == 2:
            Aj = m.i
            i = 0
            while i < m.nz:
                y = gsl_vector_complex_get(x, Aj[0][Aj[1] + i])
                yr = y[0]
                yi = y[1]
                ar = Ad_b[Ad_o + 2 * i]
                ai = Ad_b[Ad_o + (2 * i + 1)]
                Ad_b[Ad_o + 2 * i] = ar * yr - ai * yi
                Ad_b[Ad_o + (2 * i + 1)] = ai * yr + ar * yi
                i += 1
        elif m.sptype == 0:
            Aj = m.p
            i = 0
            while i < m.nz:
                y = gsl_vector_complex_get(x, Aj[0][Aj[1] + i])
                yr = y[0]
                yi = y[1]
                ar = Ad_b[Ad_o + 2 * i]
                ai = Ad_b[Ad_o + (2 * i + 1)]
                Ad_b[Ad_o + 2 * i] = ar * yr - ai * yi
                Ad_b[Ad_o + (2 * i + 1)] = ai * yr + ar * yi
                i += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def gsl_spmatrix_complex_scale_rows(m, x):
    if m.size1 != x.size:
        gsl_error('x vector length does not match matrix', 19)
        return 19
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        if m.sptype == 1:
            Ai = m.i
            i = 0
            while i < m.nz:
                y = gsl_vector_complex_get(x, Ai[0][Ai[1] + i])
                yr = y[0]
                yi = y[1]
                ar = Ad_b[Ad_o + 2 * i]
                ai = Ad_b[Ad_o + (2 * i + 1)]
                Ad_b[Ad_o + 2 * i] = ar * yr - ai * yi
                Ad_b[Ad_o + (2 * i + 1)] = ai * yr + ar * yi
                i += 1
        elif m.sptype == 2:
            Ap = m.p
            Ap_b, Ap_o = Ap or _N
            for i in range(m.size1):
                y = gsl_vector_complex_get(x, i)
                yr = y[0]
                yi = y[1]
                p = Ap_b[Ap_o + i]
                while p < Ap_b[Ap_o + (i + 1)]:
                    ar = Ad_b[Ad_o + 2 * p]
                    ai = Ad_b[Ad_o + (2 * p + 1)]
                    Ad_b[Ad_o + 2 * p] = ar * yr - ai * yi
                    Ad_b[Ad_o + (2 * p + 1)] = ai * yr + ar * yi
                    p += 1
        elif m.sptype == 0:
            Ai = m.i
            i = 0
            while i < m.nz:
                y = gsl_vector_complex_get(x, Ai[0][Ai[1] + i])
                yr = y[0]
                yi = y[1]
                ar = Ad_b[Ad_o + 2 * i]
                ai = Ad_b[Ad_o + (2 * i + 1)]
                Ad_b[Ad_o + 2 * i] = ar * yr - ai * yi
                Ad_b[Ad_o + (2 * i + 1)] = ai * yr + ar * yi
                i += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def gsl_spmatrix_complex_add(c, a, b):
    M = a.size1
    N = a.size2
    if ((b.size1 != M or b.size2 != N) or c.size1 != M) or c.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    elif a.sptype != b.sptype or a.sptype != c.sptype:
        gsl_error('matrices must have same sparse storage format', 4)
        return 4
    elif a.sptype == 0:
        gsl_error('COO format not yet supported', 4)
        return 4
    elif c is a or c is b:
        gsl_error('output matrix c must be distinct from a and b', 4)
        return 4
    else:
        status = 0
        w = _un(a.work.work_void, 4, 0)
        w_b, w_o = w or _N
        x = _un(c.work.work_void, 8, 0.0)
        x_b, x_o = x or _N
        nz = 0
        if a.sptype == 1:
            inner_size = M
            outer_size = N
        elif a.sptype == 2:
            inner_size = N
            outer_size = M
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        if c.nzmax < a.nz + b.nz:
            status = gsl_spmatrix_complex_realloc(a.nz + b.nz, c)
            if status:
                return status
        for j in range(inner_size):
            w_b[w_o + j] = 0
        else:
            j = max(0, inner_size)
        Ci = c.i
        Cp = c.p
        Cd = c.data
        for j in range(outer_size):
            Cp[0][Cp[1] + j] = nz
            nz = spmatrix_complex_scatter(a, j, w, x, j + 1, c, nz)
            nz = spmatrix_complex_scatter(b, j, w, x, j + 1, c, nz)
            for p in range(Cp[0][Cp[1] + j], nz):
                Cd[0][Cd[1] + 2 * p] = x_b[x_o + 2 * Ci[0][Ci[1] + p]]
                Cd[0][Cd[1] + (2 * p + 1)] = x_b[x_o + (2 * Ci[0][Ci[1] + p] + 1)]
        else:
            j = max(0, outer_size)
        Cp[0][Cp[1] + j] = nz
        c.nz = nz
        return status

def gsl_spmatrix_complex_dense_add(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        bd = b.data
        bd_b, bd_o = bd or _N
        if b.nz == 0:
            return 0
        if b.sptype == 0:
            bi = b.i
            bj = b.p
            for n in range(b.nz):
                idx = 2 * (bi[0][bi[1] + n] * tda_a + bj[0][bj[1] + n]) & 18446744073709551615
                a.data[0][a.data[1] + idx] += bd_b[bd_o + 2 * n]
                a.data[0][a.data[1] + (idx + 1)] += bd_b[bd_o + (2 * n + 1)]
        elif b.sptype == 1:
            bi = b.i
            bp = b.p
            for j in range(N):
                p = bp[0][bp[1] + j]
                while p < bp[0][bp[1] + (j + 1)]:
                    idx = 2 * (bi[0][bi[1] + p] * tda_a + j) & 18446744073709551615
                    a.data[0][a.data[1] + idx] += bd_b[bd_o + 2 * p]
                    a.data[0][a.data[1] + (idx + 1)] += bd_b[bd_o + (2 * p + 1)]
                    p += 1
        elif b.sptype == 2:
            bj = b.i
            bp = b.p
            for i in range(M):
                p = bp[0][bp[1] + i]
                while p < bp[0][bp[1] + (i + 1)]:
                    idx = 2 * (i * tda_a + bj[0][bj[1] + p]) & 18446744073709551615
                    a.data[0][a.data[1] + idx] += bd_b[bd_o + 2 * p]
                    a.data[0][a.data[1] + (idx + 1)] += bd_b[bd_o + (2 * p + 1)]
                    p += 1
        return 0

def gsl_spmatrix_complex_add_to_dense(a, b):
    return gsl_spmatrix_complex_dense_add(a, b)

def gsl_spmatrix_complex_dense_sub(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        bd = b.data
        bd_b, bd_o = bd or _N
        if b.nz == 0:
            return 0
        if b.sptype == 0:
            bi = b.i
            bj = b.p
            for n in range(b.nz):
                idx = 2 * (bi[0][bi[1] + n] * tda_a + bj[0][bj[1] + n]) & 18446744073709551615
                a.data[0][a.data[1] + idx] -= bd_b[bd_o + 2 * n]
                a.data[0][a.data[1] + (idx + 1)] -= bd_b[bd_o + (2 * n + 1)]
        elif b.sptype == 1:
            bi = b.i
            bp = b.p
            for j in range(N):
                p = bp[0][bp[1] + j]
                while p < bp[0][bp[1] + (j + 1)]:
                    idx = 2 * (bi[0][bi[1] + p] * tda_a + j) & 18446744073709551615
                    a.data[0][a.data[1] + idx] -= bd_b[bd_o + 2 * p]
                    a.data[0][a.data[1] + (idx + 1)] -= bd_b[bd_o + (2 * p + 1)]
                    p += 1
        elif b.sptype == 2:
            bj = b.i
            bp = b.p
            for i in range(M):
                p = bp[0][bp[1] + i]
                while p < bp[0][bp[1] + (i + 1)]:
                    idx = 2 * (i * tda_a + bj[0][bj[1] + p]) & 18446744073709551615
                    a.data[0][a.data[1] + idx] -= bd_b[bd_o + 2 * p]
                    a.data[0][a.data[1] + (idx + 1)] -= bd_b[bd_o + (2 * p + 1)]
                    p += 1
        return 0

def gsl_spmatrix_complex_d2sp(T, A):
    if T.size1 != A.size1 or T.size2 != A.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    elif not T.sptype == 0:
        gsl_error('sparse matrix must be in COO format', 4)
        return 4
    else:
        gsl_spmatrix_complex_set_zero(T)
        for i in range(A.size1):
            for j in range(A.size2):
                x = gsl_matrix_complex_get(A, i, j)
                if not (x[0] == 0.0 and x[1] == 0.0):
                    gsl_spmatrix_complex_set(T, i, j, x)
        return 0

def gsl_spmatrix_complex_sp2d(A, S):
    if A.size1 != S.size1 or A.size2 != S.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        gsl_matrix_complex_set_zero(A)
        if S.sptype == 0:
            n = 0
            while n < S.nz:
                i = S.i[0][S.i[1] + n]
                j = S.p[0][S.p[1] + n]
                x = S.data[0][S.data[1] + 2 * n:S.data[1] + 2 * n + 2]
                gsl_matrix_complex_set(A, i, j, x)
                n += 1
        elif S.sptype == 2:
            Sj = S.i
            Sj_b, Sj_o = Sj or _N
            Sp = S.p
            Sd = S.data
            for i_1 in range(S.size1):
                p = Sp[0][Sp[1] + i_1]
                while p < Sp[0][Sp[1] + (i_1 + 1)]:
                    x = [0.0, 0.0]
                    x[0] = Sd[0][Sd[1] + 2 * p]
                    x[1] = Sd[0][Sd[1] + (2 * p + 1)]
                    gsl_matrix_complex_set(A, i_1, Sj_b[Sj_o + p], x)
                    p += 1
            else:
                i_1 = max(0, S.size1)
        elif S.sptype == 1:
            Si = S.i
            Si_b, Si_o = Si or _N
            Sp = S.p
            Sd = S.data
            for j_1 in range(S.size2):
                p = Sp[0][Sp[1] + j_1]
                while p < Sp[0][Sp[1] + (j_1 + 1)]:
                    x = [0.0, 0.0]
                    x[0] = Sd[0][Sd[1] + 2 * p]
                    x[1] = Sd[0][Sd[1] + (2 * p + 1)]
                    gsl_matrix_complex_set(A, Si_b[Si_o + p], j_1, x)
                    p += 1
            else:
                j_1 = max(0, S.size2)
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def spmatrix_complex_scatter(A, j, w, x, mark, C, nz):
    w_b, w_o = w or _N
    x_b, x_o = x or _N
    Ai = A.i
    Ai_b, Ai_o = Ai or _N
    Ap = A.p
    Ap_b, Ap_o = Ap or _N
    Ad = A.data
    Ad_b, Ad_o = Ad or _N
    Ci = C.i
    Ci_b, Ci_o = Ci or _N
    p = Ap_b[Ap_o + j]
    while p < Ap_b[Ap_o + (j + 1)]:
        i = Ai_b[Ai_o + p]
        if w_b[w_o + i] < mark:
            w_b[w_o + i] = mark
            Ci_b[Ci_o + ((nz := (nz + 1)) - 1)] = i
            x_b[x_o + 2 * i] = Ad_b[Ad_o + 2 * p]
            x_b[x_o + (2 * i + 1)] = Ad_b[Ad_o + (2 * p + 1)]
        else:
            x_b[x_o + 2 * i] += Ad_b[Ad_o + 2 * p]
            x_b[x_o + (2 * i + 1)] += Ad_b[Ad_o + (2 * p + 1)]
        p += 1
    return nz

def gsl_spmatrix_scale(m, x):
    for i in range(m.nz):
        m.data[0][m.data[1] + i] *= x
    return 0

def gsl_spmatrix_scale_columns(m, x):
    if m.size2 != x.size:
        gsl_error('x vector length does not match matrix', 19)
        return 19
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        if m.sptype == 1:
            Ap = m.p
            Ap_b, Ap_o = Ap or _N
            for j in range(m.size2):
                xj = x.data[0][x.data[1] + j * x.stride]
                p = Ap_b[Ap_o + j]
                while p < Ap_b[Ap_o + (j + 1)]:
                    Ad_b[Ad_o + p] *= xj
                    p += 1
        elif m.sptype == 2:
            Aj = m.i
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Aj[0][Aj[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        elif m.sptype == 0:
            Aj = m.p
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Aj[0][Aj[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def gsl_spmatrix_scale_rows(m, x):
    if m.size1 != x.size:
        gsl_error('x vector length does not match matrix', 19)
        return 19
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        if m.sptype == 1:
            Ai = m.i
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Ai[0][Ai[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        elif m.sptype == 2:
            Ap = m.p
            Ap_b, Ap_o = Ap or _N
            for i in range(m.size1):
                xi = x.data[0][x.data[1] + i * x.stride]
                p = Ap_b[Ap_o + i]
                while p < Ap_b[Ap_o + (i + 1)]:
                    Ad_b[Ad_o + p] *= xi
                    p += 1
        elif m.sptype == 0:
            Ai = m.i
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Ai[0][Ai[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def gsl_spmatrix_add(c, a, b):
    M = a.size1
    N = a.size2
    if ((b.size1 != M or b.size2 != N) or c.size1 != M) or c.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    elif a.sptype != b.sptype or a.sptype != c.sptype:
        gsl_error('matrices must have same sparse storage format', 4)
        return 4
    elif a.sptype == 0:
        gsl_error('COO format not yet supported', 4)
        return 4
    elif c is a or c is b:
        gsl_error('output matrix c must be distinct from a and b', 4)
        return 4
    else:
        status = 0
        w = _un(a.work.work_void, 4, 0)
        w_b, w_o = w or _N
        x = _un(c.work.work_void, 8, 0.0)
        x_b, x_o = x or _N
        nz = 0
        if a.sptype == 1:
            inner_size = M
            outer_size = N
        elif a.sptype == 2:
            inner_size = N
            outer_size = M
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        if c.nzmax < a.nz + b.nz:
            status = gsl_spmatrix_realloc(a.nz + b.nz, c)
            if status:
                return status
        for j in range(inner_size):
            w_b[w_o + j] = 0
        else:
            j = max(0, inner_size)
        Ci = c.i
        Cp = c.p
        Cd = c.data
        for j in range(outer_size):
            Cp[0][Cp[1] + j] = nz
            nz = spmatrix_scatter(a, j, w, x, j + 1, c, nz)
            nz = spmatrix_scatter(b, j, w, x, j + 1, c, nz)
            for p in range(Cp[0][Cp[1] + j], nz):
                Cd[0][Cd[1] + p] = x_b[x_o + Ci[0][Ci[1] + p]]
        else:
            j = max(0, outer_size)
        Cp[0][Cp[1] + j] = nz
        c.nz = nz
        return status

def gsl_spmatrix_dense_add(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        bd = b.data
        bd_b, bd_o = bd or _N
        if b.nz == 0:
            return 0
        if b.sptype == 0:
            bi = b.i
            bj = b.p
            for n in range(b.nz):
                a.data[0][a.data[1] + (bi[0][bi[1] + n] * tda_a + bj[0][bj[1] + n])] += bd_b[bd_o + n]
        elif b.sptype == 1:
            bi = b.i
            bp = b.p
            for j in range(N):
                p = bp[0][bp[1] + j]
                while p < bp[0][bp[1] + (j + 1)]:
                    a.data[0][a.data[1] + (bi[0][bi[1] + p] * tda_a + j)] += bd_b[bd_o + p]
                    p += 1
        elif b.sptype == 2:
            bj = b.i
            bp = b.p
            for i in range(M):
                p = bp[0][bp[1] + i]
                while p < bp[0][bp[1] + (i + 1)]:
                    a.data[0][a.data[1] + (i * tda_a + bj[0][bj[1] + p])] += bd_b[bd_o + p]
                    p += 1
        return 0

def gsl_spmatrix_add_to_dense(a, b):
    return gsl_spmatrix_dense_add(a, b)

def gsl_spmatrix_dense_sub(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        bd = b.data
        bd_b, bd_o = bd or _N
        if b.nz == 0:
            return 0
        if b.sptype == 0:
            bi = b.i
            bj = b.p
            for n in range(b.nz):
                a.data[0][a.data[1] + (bi[0][bi[1] + n] * tda_a + bj[0][bj[1] + n])] -= bd_b[bd_o + n]
        elif b.sptype == 1:
            bi = b.i
            bp = b.p
            for j in range(N):
                p = bp[0][bp[1] + j]
                while p < bp[0][bp[1] + (j + 1)]:
                    a.data[0][a.data[1] + (bi[0][bi[1] + p] * tda_a + j)] -= bd_b[bd_o + p]
                    p += 1
        elif b.sptype == 2:
            bj = b.i
            bp = b.p
            for i in range(M):
                p = bp[0][bp[1] + i]
                while p < bp[0][bp[1] + (i + 1)]:
                    a.data[0][a.data[1] + (i * tda_a + bj[0][bj[1] + p])] -= bd_b[bd_o + p]
                    p += 1
        return 0

def gsl_spmatrix_d2sp(T, A):
    if T.size1 != A.size1 or T.size2 != A.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    elif not T.sptype == 0:
        gsl_error('sparse matrix must be in COO format', 4)
        return 4
    else:
        gsl_spmatrix_set_zero(T)
        for i in range(A.size1):
            for j in range(A.size2):
                x = A.data[0][A.data[1] + i * A.tda + j]
                if x != 0.0:
                    gsl_spmatrix_set(T, i, j, x)
        return 0

def gsl_spmatrix_sp2d(A, S):
    if A.size1 != S.size1 or A.size2 != S.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        gsl_matrix_set_zero(A)
        if S.sptype == 0:
            n = 0
            while n < S.nz:
                i = S.i[0][S.i[1] + n]
                j = S.p[0][S.p[1] + n]
                x = S.data[0][S.data[1] + n]
                gsl_matrix_set(A, i, j, x)
                n += 1
        elif S.sptype == 2:
            Sj = S.i
            Sj_b, Sj_o = Sj or _N
            Sp = S.p
            Sd = S.data
            for i_1 in range(S.size1):
                p = Sp[0][Sp[1] + i_1]
                while p < Sp[0][Sp[1] + (i_1 + 1)]:
                    gsl_matrix_set(A, i_1, Sj_b[Sj_o + p], Sd[0][Sd[1] + p])
                    p += 1
            else:
                i_1 = max(0, S.size1)
        elif S.sptype == 1:
            Si = S.i
            Si_b, Si_o = Si or _N
            Sp = S.p
            Sd = S.data
            for j_1 in range(S.size2):
                p = Sp[0][Sp[1] + j_1]
                while p < Sp[0][Sp[1] + (j_1 + 1)]:
                    gsl_matrix_set(A, Si_b[Si_o + p], j_1, Sd[0][Sd[1] + p])
                    p += 1
            else:
                j_1 = max(0, S.size2)
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def spmatrix_scatter(A, j, w, x, mark, C, nz):
    w_b, w_o = w or _N
    x_b, x_o = x or _N
    Ai = A.i
    Ai_b, Ai_o = Ai or _N
    Ap = A.p
    Ap_b, Ap_o = Ap or _N
    Ad = A.data
    Ad_b, Ad_o = Ad or _N
    Ci = C.i
    Ci_b, Ci_o = Ci or _N
    p = Ap_b[Ap_o + j]
    while p < Ap_b[Ap_o + (j + 1)]:
        i = Ai_b[Ai_o + p]
        if w_b[w_o + i] < mark:
            w_b[w_o + i] = mark
            Ci_b[Ci_o + ((nz := (nz + 1)) - 1)] = i
            x_b[x_o + i] = Ad_b[Ad_o + p]
        else:
            x_b[x_o + i] += Ad_b[Ad_o + p]
        p += 1
    return nz

def gsl_spmatrix_int_scale(m, x):
    for i in range(m.nz):
        m.data[0][m.data[1] + i] *= x
    return 0

def gsl_spmatrix_int_scale_columns(m, x):
    if m.size2 != x.size:
        gsl_error('x vector length does not match matrix', 19)
        return 19
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        if m.sptype == 1:
            Ap = m.p
            Ap_b, Ap_o = Ap or _N
            for j in range(m.size2):
                xj = x.data[0][x.data[1] + j * x.stride]
                p = Ap_b[Ap_o + j]
                while p < Ap_b[Ap_o + (j + 1)]:
                    Ad_b[Ad_o + p] *= xj
                    p += 1
        elif m.sptype == 2:
            Aj = m.i
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Aj[0][Aj[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        elif m.sptype == 0:
            Aj = m.p
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Aj[0][Aj[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def gsl_spmatrix_int_scale_rows(m, x):
    if m.size1 != x.size:
        gsl_error('x vector length does not match matrix', 19)
        return 19
    else:
        Ad = m.data
        Ad_b, Ad_o = Ad or _N
        if m.sptype == 1:
            Ai = m.i
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Ai[0][Ai[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        elif m.sptype == 2:
            Ap = m.p
            Ap_b, Ap_o = Ap or _N
            for i in range(m.size1):
                xi = x.data[0][x.data[1] + i * x.stride]
                p = Ap_b[Ap_o + i]
                while p < Ap_b[Ap_o + (i + 1)]:
                    Ad_b[Ad_o + p] *= xi
                    p += 1
        elif m.sptype == 0:
            Ai = m.i
            i = 0
            while i < m.nz:
                y = x.data[0][x.data[1] + Ai[0][Ai[1] + i] * x.stride]
                Ad_b[Ad_o + i] *= y
                i += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def gsl_spmatrix_int_add(c, a, b):
    M = a.size1
    N = a.size2
    if ((b.size1 != M or b.size2 != N) or c.size1 != M) or c.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    elif a.sptype != b.sptype or a.sptype != c.sptype:
        gsl_error('matrices must have same sparse storage format', 4)
        return 4
    elif a.sptype == 0:
        gsl_error('COO format not yet supported', 4)
        return 4
    elif c is a or c is b:
        gsl_error('output matrix c must be distinct from a and b', 4)
        return 4
    else:
        status = 0
        w = _un(a.work.work_void, 4, 0)
        w_b, w_o = w or _N
        x = _un(c.work.work_void, 4, 0)
        x_b, x_o = x or _N
        nz = 0
        if a.sptype == 1:
            inner_size = M
            outer_size = N
        elif a.sptype == 2:
            inner_size = N
            outer_size = M
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        if c.nzmax < a.nz + b.nz:
            status = gsl_spmatrix_int_realloc(a.nz + b.nz, c)
            if status:
                return status
        for j in range(inner_size):
            w_b[w_o + j] = 0
        else:
            j = max(0, inner_size)
        Ci = c.i
        Cp = c.p
        Cd = c.data
        for j in range(outer_size):
            Cp[0][Cp[1] + j] = nz
            nz = spmatrix_int_scatter(a, j, w, x, j + 1, c, nz)
            nz = spmatrix_int_scatter(b, j, w, x, j + 1, c, nz)
            for p in range(Cp[0][Cp[1] + j], nz):
                Cd[0][Cd[1] + p] = x_b[x_o + Ci[0][Ci[1] + p]]
        else:
            j = max(0, outer_size)
        Cp[0][Cp[1] + j] = nz
        c.nz = nz
        return status

def gsl_spmatrix_int_dense_add(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        bd = b.data
        bd_b, bd_o = bd or _N
        if b.nz == 0:
            return 0
        if b.sptype == 0:
            bi = b.i
            bj = b.p
            for n in range(b.nz):
                a.data[0][a.data[1] + (bi[0][bi[1] + n] * tda_a + bj[0][bj[1] + n])] += bd_b[bd_o + n]
        elif b.sptype == 1:
            bi = b.i
            bp = b.p
            for j in range(N):
                p = bp[0][bp[1] + j]
                while p < bp[0][bp[1] + (j + 1)]:
                    a.data[0][a.data[1] + (bi[0][bi[1] + p] * tda_a + j)] += bd_b[bd_o + p]
                    p += 1
        elif b.sptype == 2:
            bj = b.i
            bp = b.p
            for i in range(M):
                p = bp[0][bp[1] + i]
                while p < bp[0][bp[1] + (i + 1)]:
                    a.data[0][a.data[1] + (i * tda_a + bj[0][bj[1] + p])] += bd_b[bd_o + p]
                    p += 1
        return 0

def gsl_spmatrix_int_add_to_dense(a, b):
    return gsl_spmatrix_int_dense_add(a, b)

def gsl_spmatrix_int_dense_sub(a, b):
    M = a.size1
    N = a.size2
    if b.size1 != M or b.size2 != N:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        tda_a = a.tda
        bd = b.data
        bd_b, bd_o = bd or _N
        if b.nz == 0:
            return 0
        if b.sptype == 0:
            bi = b.i
            bj = b.p
            for n in range(b.nz):
                a.data[0][a.data[1] + (bi[0][bi[1] + n] * tda_a + bj[0][bj[1] + n])] -= bd_b[bd_o + n]
        elif b.sptype == 1:
            bi = b.i
            bp = b.p
            for j in range(N):
                p = bp[0][bp[1] + j]
                while p < bp[0][bp[1] + (j + 1)]:
                    a.data[0][a.data[1] + (bi[0][bi[1] + p] * tda_a + j)] -= bd_b[bd_o + p]
                    p += 1
        elif b.sptype == 2:
            bj = b.i
            bp = b.p
            for i in range(M):
                p = bp[0][bp[1] + i]
                while p < bp[0][bp[1] + (i + 1)]:
                    a.data[0][a.data[1] + (i * tda_a + bj[0][bj[1] + p])] -= bd_b[bd_o + p]
                    p += 1
        return 0

def gsl_spmatrix_int_d2sp(T, A):
    if T.size1 != A.size1 or T.size2 != A.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    elif not T.sptype == 0:
        gsl_error('sparse matrix must be in COO format', 4)
        return 4
    else:
        gsl_spmatrix_int_set_zero(T)
        for i in range(A.size1):
            for j in range(A.size2):
                x = gsl_matrix_int_get(A, i, j)
                if x != 0:
                    gsl_spmatrix_int_set(T, i, j, x)
        return 0

def gsl_spmatrix_int_sp2d(A, S):
    if A.size1 != S.size1 or A.size2 != S.size2:
        gsl_error('matrices must have same dimensions', 19)
        return 19
    else:
        gsl_matrix_int_set_zero(A)
        if S.sptype == 0:
            n = 0
            while n < S.nz:
                i = S.i[0][S.i[1] + n]
                j = S.p[0][S.p[1] + n]
                x = S.data[0][S.data[1] + n]
                gsl_matrix_int_set(A, i, j, x)
                n += 1
        elif S.sptype == 2:
            Sj = S.i
            Sj_b, Sj_o = Sj or _N
            Sp = S.p
            Sd = S.data
            for i_1 in range(S.size1):
                p = Sp[0][Sp[1] + i_1]
                while p < Sp[0][Sp[1] + (i_1 + 1)]:
                    gsl_matrix_int_set(A, i_1, Sj_b[Sj_o + p], Sd[0][Sd[1] + p])
                    p += 1
            else:
                i_1 = max(0, S.size1)
        elif S.sptype == 1:
            Si = S.i
            Si_b, Si_o = Si or _N
            Sp = S.p
            Sd = S.data
            for j_1 in range(S.size2):
                p = Sp[0][Sp[1] + j_1]
                while p < Sp[0][Sp[1] + (j_1 + 1)]:
                    gsl_matrix_int_set(A, Si_b[Si_o + p], j_1, Sd[0][Sd[1] + p])
                    p += 1
            else:
                j_1 = max(0, S.size2)
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        return 0

def spmatrix_int_scatter(A, j, w, x, mark, C, nz):
    w_b, w_o = w or _N
    x_b, x_o = x or _N
    Ai = A.i
    Ai_b, Ai_o = Ai or _N
    Ap = A.p
    Ap_b, Ap_o = Ap or _N
    Ad = A.data
    Ad_b, Ad_o = Ad or _N
    Ci = C.i
    Ci_b, Ci_o = Ci or _N
    p = Ap_b[Ap_o + j]
    while p < Ap_b[Ap_o + (j + 1)]:
        i = Ai_b[Ai_o + p]
        if w_b[w_o + i] < mark:
            w_b[w_o + i] = mark
            Ci_b[Ci_o + ((nz := (nz + 1)) - 1)] = i
            x_b[x_o + i] = Ad_b[Ad_o + p]
        else:
            x_b[x_o + i] += Ad_b[Ad_o + p]
        p += 1
    return nz
from .._err import gsl_error
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_set, gsl_matrix_get, gsl_matrix_int_get, gsl_matrix_int_set, gsl_matrix_set
from ..matrix.init import gsl_matrix_complex_set_zero, gsl_matrix_int_set_zero, gsl_matrix_set_zero
from ..spmatrix.init import gsl_spmatrix_complex_realloc, gsl_spmatrix_complex_set_zero, gsl_spmatrix_int_realloc, gsl_spmatrix_int_set_zero, gsl_spmatrix_realloc, gsl_spmatrix_set_zero
from ..spmatrix.getset import gsl_spmatrix_complex_set, gsl_spmatrix_int_set, gsl_spmatrix_set
from ..vector.vector import gsl_vector_complex_get, gsl_vector_get, gsl_vector_int_get
