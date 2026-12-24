"""Translated from spmatrix/swap.c of the GNU Scientific Library 2.9.
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _binc, _un

def gsl_spmatrix_complex_transpose(m):
    if m.size1 != m.size2:
        tmp = m.size1
        m.size1 = m.size2
        m.size2 = tmp
    if m.sptype == 0:
        for n in range(m.nz):
            tmp_1 = m.p[0][m.p[1] + n]
            m.p[0][m.p[1] + n] = m.i[0][m.i[1] + n]
            m.i[0][m.i[1] + n] = tmp_1
        gsl_spmatrix_complex_tree_rebuild(m)
    elif m.sptype == 1:
        m.sptype = 2
    elif m.sptype == 2:
        m.sptype = 1
    else:
        gsl_error('unknown sparse matrix type', 4)
        return 4
    return 0

def gsl_spmatrix_complex_transpose2(m):
    return gsl_spmatrix_complex_transpose(m)

def gsl_spmatrix_complex_transpose_memcpy(dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size2 or N != dest.size1:
        gsl_error('dimensions of dest must be transpose of src matrix', 19)
        return 19
    elif dest.sptype != src.sptype:
        gsl_error('cannot copy matrices of different storage formats', 4)
        return 4
    else:
        status = 0
        nz = src.nz
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_complex_realloc(src.nz, dest)
            if status:
                return status
        if src.sptype == 0:
            for n in range(nz):
                dest.i[0][dest.i[1] + n] = src.p[0][src.p[1] + n]
                dest.p[0][dest.p[1] + n] = src.i[0][src.i[1] + n]
                for r in range(2):
                    dest.data[0][dest.data[1] + (2 * n + r)] = src.data[0][src.data[1] + (2 * n + r)]
                ptr = gsl_bst_insert((dest.data[0], dest.data[1] + 2 * n), dest.tree)
                if ptr is not None:
                    gsl_error('detected duplicate entry', 4)
                    return 4
        elif src.sptype == 1:
            Ai = src.i
            Ai_b, Ai_o = Ai or _N
            Ap = src.p
            Ad = src.data
            ATi = dest.i
            ATi_b, ATi_o = ATi or _N
            ATp = dest.p
            ATd = dest.data
            w = _un(dest.work.work_void, 4, 0)
            for j in range(M + 1):
                ATp[0][ATp[1] + j] = 0
            for j in range(nz):
                ATp[0][ATp[1] + Ai_b[Ai_o + j]] += 1
            gsl_spmatrix_cumsum(M, ATp)
            for j in range(M):
                w[0][w[1] + j] = ATp[0][ATp[1] + j]
            for j in range(N):
                p = Ap[0][Ap[1] + j]
                while p < Ap[0][Ap[1] + (j + 1)]:
                    k = _binc(w[0], w[1] + Ai_b[Ai_o + p], 1, 1)
                    ATi_b[ATi_o + k] = j
                    for r in range(2):
                        ATd[0][ATd[1] + (2 * k + r)] = Ad[0][Ad[1] + (2 * p + r)]
                    p += 1
        elif src.sptype == 2:
            Aj = src.i
            Aj_b, Aj_o = Aj or _N
            Ap = src.p
            Ad = src.data
            ATj = dest.i
            ATj_b, ATj_o = ATj or _N
            ATp = dest.p
            ATd = dest.data
            w = _un(dest.work.work_void, 4, 0)
            for i in range(N + 1):
                ATp[0][ATp[1] + i] = 0
            for i in range(nz):
                ATp[0][ATp[1] + Aj_b[Aj_o + i]] += 1
            gsl_spmatrix_cumsum(N, ATp)
            for i in range(N):
                w[0][w[1] + i] = ATp[0][ATp[1] + i]
            for i in range(M):
                p = Ap[0][Ap[1] + i]
                while p < Ap[0][Ap[1] + (i + 1)]:
                    k_1 = _binc(w[0], w[1] + Aj_b[Aj_o + p], 1, 1) & 18446744073709551615
                    ATj_b[ATj_o + k_1] = i
                    for r in range(2):
                        ATd[0][ATd[1] + (2 * k_1 + r)] = Ad[0][Ad[1] + (2 * p + r)]
                    p += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        dest.nz = nz
        return status

def gsl_spmatrix_transpose(m):
    if m.size1 != m.size2:
        tmp = m.size1
        m.size1 = m.size2
        m.size2 = tmp
    if m.sptype == 0:
        for n in range(m.nz):
            tmp_1 = m.p[0][m.p[1] + n]
            m.p[0][m.p[1] + n] = m.i[0][m.i[1] + n]
            m.i[0][m.i[1] + n] = tmp_1
        gsl_spmatrix_tree_rebuild(m)
    elif m.sptype == 1:
        m.sptype = 2
    elif m.sptype == 2:
        m.sptype = 1
    else:
        gsl_error('unknown sparse matrix type', 4)
        return 4
    return 0

def gsl_spmatrix_transpose2(m):
    return gsl_spmatrix_transpose(m)

def gsl_spmatrix_transpose_memcpy(dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size2 or N != dest.size1:
        gsl_error('dimensions of dest must be transpose of src matrix', 19)
        return 19
    elif dest.sptype != src.sptype:
        gsl_error('cannot copy matrices of different storage formats', 4)
        return 4
    else:
        status = 0
        nz = src.nz
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_realloc(src.nz, dest)
            if status:
                return status
        if src.sptype == 0:
            for n in range(nz):
                dest.i[0][dest.i[1] + n] = src.p[0][src.p[1] + n]
                dest.p[0][dest.p[1] + n] = src.i[0][src.i[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
                ptr = gsl_bst_insert((dest.data[0], dest.data[1] + n), dest.tree)
                if ptr is not None:
                    gsl_error('detected duplicate entry', 4)
                    return 4
        elif src.sptype == 1:
            Ai = src.i
            Ai_b, Ai_o = Ai or _N
            Ap = src.p
            Ad = src.data
            ATi = dest.i
            ATi_b, ATi_o = ATi or _N
            ATp = dest.p
            ATd = dest.data
            w = _un(dest.work.work_void, 4, 0)
            for j in range(M + 1):
                ATp[0][ATp[1] + j] = 0
            for j in range(nz):
                ATp[0][ATp[1] + Ai_b[Ai_o + j]] += 1
            gsl_spmatrix_cumsum(M, ATp)
            for j in range(M):
                w[0][w[1] + j] = ATp[0][ATp[1] + j]
            for j in range(N):
                p = Ap[0][Ap[1] + j]
                while p < Ap[0][Ap[1] + (j + 1)]:
                    k = _binc(w[0], w[1] + Ai_b[Ai_o + p], 1, 1)
                    ATi_b[ATi_o + k] = j
                    for r in range(1):
                        ATd[0][ATd[1] + (k + r)] = Ad[0][Ad[1] + (p + r)]
                    p += 1
        elif src.sptype == 2:
            Aj = src.i
            Aj_b, Aj_o = Aj or _N
            Ap = src.p
            Ad = src.data
            ATj = dest.i
            ATj_b, ATj_o = ATj or _N
            ATp = dest.p
            ATd = dest.data
            w = _un(dest.work.work_void, 4, 0)
            for i in range(N + 1):
                ATp[0][ATp[1] + i] = 0
            for i in range(nz):
                ATp[0][ATp[1] + Aj_b[Aj_o + i]] += 1
            gsl_spmatrix_cumsum(N, ATp)
            for i in range(N):
                w[0][w[1] + i] = ATp[0][ATp[1] + i]
            for i in range(M):
                p = Ap[0][Ap[1] + i]
                while p < Ap[0][Ap[1] + (i + 1)]:
                    k_1 = _binc(w[0], w[1] + Aj_b[Aj_o + p], 1, 1) & 18446744073709551615
                    ATj_b[ATj_o + k_1] = i
                    for r in range(1):
                        ATd[0][ATd[1] + (k_1 + r)] = Ad[0][Ad[1] + (p + r)]
                    p += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        dest.nz = nz
        return status

def gsl_spmatrix_int_transpose(m):
    if m.size1 != m.size2:
        tmp = m.size1
        m.size1 = m.size2
        m.size2 = tmp
    if m.sptype == 0:
        for n in range(m.nz):
            tmp_1 = m.p[0][m.p[1] + n]
            m.p[0][m.p[1] + n] = m.i[0][m.i[1] + n]
            m.i[0][m.i[1] + n] = tmp_1
        gsl_spmatrix_int_tree_rebuild(m)
    elif m.sptype == 1:
        m.sptype = 2
    elif m.sptype == 2:
        m.sptype = 1
    else:
        gsl_error('unknown sparse matrix type', 4)
        return 4
    return 0

def gsl_spmatrix_int_transpose2(m):
    return gsl_spmatrix_int_transpose(m)

def gsl_spmatrix_int_transpose_memcpy(dest, src):
    M = src.size1
    N = src.size2
    if M != dest.size2 or N != dest.size1:
        gsl_error('dimensions of dest must be transpose of src matrix', 19)
        return 19
    elif dest.sptype != src.sptype:
        gsl_error('cannot copy matrices of different storage formats', 4)
        return 4
    else:
        status = 0
        nz = src.nz
        if dest.nzmax < src.nz:
            status = gsl_spmatrix_int_realloc(src.nz, dest)
            if status:
                return status
        if src.sptype == 0:
            for n in range(nz):
                dest.i[0][dest.i[1] + n] = src.p[0][src.p[1] + n]
                dest.p[0][dest.p[1] + n] = src.i[0][src.i[1] + n]
                for r in range(1):
                    dest.data[0][dest.data[1] + (n + r)] = src.data[0][src.data[1] + (n + r)]
                ptr = gsl_bst_insert((dest.data[0], dest.data[1] + n), dest.tree)
                if ptr is not None:
                    gsl_error('detected duplicate entry', 4)
                    return 4
        elif src.sptype == 1:
            Ai = src.i
            Ai_b, Ai_o = Ai or _N
            Ap = src.p
            Ad = src.data
            ATi = dest.i
            ATi_b, ATi_o = ATi or _N
            ATp = dest.p
            ATd = dest.data
            w = _un(dest.work.work_void, 4, 0)
            for j in range(M + 1):
                ATp[0][ATp[1] + j] = 0
            for j in range(nz):
                ATp[0][ATp[1] + Ai_b[Ai_o + j]] += 1
            gsl_spmatrix_cumsum(M, ATp)
            for j in range(M):
                w[0][w[1] + j] = ATp[0][ATp[1] + j]
            for j in range(N):
                p = Ap[0][Ap[1] + j]
                while p < Ap[0][Ap[1] + (j + 1)]:
                    k = _binc(w[0], w[1] + Ai_b[Ai_o + p], 1, 1)
                    ATi_b[ATi_o + k] = j
                    for r in range(1):
                        ATd[0][ATd[1] + (k + r)] = Ad[0][Ad[1] + (p + r)]
                    p += 1
        elif src.sptype == 2:
            Aj = src.i
            Aj_b, Aj_o = Aj or _N
            Ap = src.p
            Ad = src.data
            ATj = dest.i
            ATj_b, ATj_o = ATj or _N
            ATp = dest.p
            ATd = dest.data
            w = _un(dest.work.work_void, 4, 0)
            for i in range(N + 1):
                ATp[0][ATp[1] + i] = 0
            for i in range(nz):
                ATp[0][ATp[1] + Aj_b[Aj_o + i]] += 1
            gsl_spmatrix_cumsum(N, ATp)
            for i in range(N):
                w[0][w[1] + i] = ATp[0][ATp[1] + i]
            for i in range(M):
                p = Ap[0][Ap[1] + i]
                while p < Ap[0][Ap[1] + (i + 1)]:
                    k_1 = _binc(w[0], w[1] + Aj_b[Aj_o + p], 1, 1) & 18446744073709551615
                    ATj_b[ATj_o + k_1] = i
                    for r in range(1):
                        ATd[0][ATd[1] + (k_1 + r)] = Ad[0][Ad[1] + (p + r)]
                    p += 1
        else:
            gsl_error('unknown sparse matrix type', 4)
            return 4
        dest.nz = nz
        return status
from .._bst import gsl_bst_insert
from .._err import gsl_error
from ..spmatrix.init import gsl_spmatrix_complex_realloc, gsl_spmatrix_complex_tree_rebuild, gsl_spmatrix_int_realloc, gsl_spmatrix_int_tree_rebuild, gsl_spmatrix_realloc, gsl_spmatrix_tree_rebuild
from ..spmatrix.util import gsl_spmatrix_cumsum
