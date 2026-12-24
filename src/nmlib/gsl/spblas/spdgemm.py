"""Translated from spblas/spdgemm.c of the GNU Scientific Library 2.9.
Copyright (C) 2014 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _un

def gsl_spblas_dgemm(alpha, A, B, C):
    if (A.size2 != B.size1 or A.size1 != C.size1) or B.size2 != C.size2:
        gsl_error('matrix dimensions do not match', 19)
        return 19
    elif A.sptype != B.sptype or A.sptype != C.sptype:
        gsl_error('matrix storage formats do not match', 4)
        return 4
    elif not A.sptype == 1:
        gsl_error('compressed column format required', 4)
        return 4
    else:
        status = 0
        M = A.size1
        N = B.size2
        Bi = B.i
        Bi_b, Bi_o = Bi or _N
        Bp = B.p
        Bp_b, Bp_o = Bp or _N
        Bd = B.data
        Bd_b, Bd_o = Bd or _N
        w = _un(A.work.work_void, 4, 0)
        w_b, w_o = w or _N
        x = _un(C.work.work_void, 8, 0.0)
        x_b, x_o = x or _N
        nz = 0
        if C.nzmax < A.nz + B.nz:
            status = gsl_spmatrix_realloc(A.nz + B.nz, C)
            if status:
                gsl_error('unable to realloc matrix C', status)
                return status
        for j in range(M):
            w_b[w_o + j] = 0
        Cp = C.p
        Ci = C.i
        Cd = C.data
        for j in range(N):
            if nz + M > C.nzmax:
                status = gsl_spmatrix_realloc(2 * C.nzmax + M, C)
                if status:
                    gsl_error('unable to realloc matrix C', status)
                    return status
                Ci = C.i
                Cd = C.data
            Cp[0][Cp[1] + j] = nz
            p = Bp_b[Bp_o + j]
            while p < Bp_b[Bp_o + (j + 1)]:
                nz = gsl_spblas_scatter(A, Bi_b[Bi_o + p], Bd_b[Bd_o + p], w, x, j + 1, C, nz)
                p += 1
            for p in range(Cp[0][Cp[1] + j], nz):
                Cd[0][Cd[1] + p] = x_b[x_o + Ci[0][Ci[1] + p]]
        Cp[0][Cp[1] + N] = nz
        C.nz = nz
        gsl_spmatrix_scale(C, alpha)
        return status

def gsl_spblas_scatter(A, j, alpha, w, x, mark, C, nz):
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
        i = Ai_b[Ai_o + p] & 18446744073709551615
        if w_b[w_o + i] < mark:
            w_b[w_o + i] = mark
            Ci_b[Ci_o + ((nz := (nz + 1)) - 1)] = i
            x_b[x_o + i] = alpha * Ad_b[Ad_o + p]
        else:
            x_b[x_o + i] += alpha * Ad_b[Ad_o + p]
        p += 1
    return nz
from .._err import gsl_error
from ..spmatrix.init import gsl_spmatrix_realloc
from ..spmatrix.oper import gsl_spmatrix_scale
