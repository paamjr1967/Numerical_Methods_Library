"""Translated from linalg/lu.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2007, 2009 Gerard Jungman, Brian Gough
Copyright (C) 2019, 2021 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _fdiv, _log
from .._types import _gsl_vector_view

def lu_pivots_to_permutation(p, npiv, signum):
    M = p.size
    mark = 9223372036854775808
    d = p.data
    d_b, d_o = d or _N
    signum[0][signum[1]] = 1
    for i in range(npiv, M):
        d_b[d_o + i] = i
    for i in range(npiv - 1, -1, -1):
        j = d_b[d_o + i]
        if j != i:
            d_b[d_o + i] = d_b[d_o + j]
            d_b[d_o + j] = i
            signum[0][signum[1]] = -signum[0][signum[1]]
    for i in range(M):
        if d_b[d_o + i] & mark:
            continue
        prev = i
        cur = d_b[d_o + i]
        while cur != i:
            next = d_b[d_o + cur]
            d_b[d_o + cur] = prev | mark
            prev = cur
            cur = next
        d_b[d_o + i] = prev | mark
    for i in range(M):
        d_b[d_o + i] = d_b[d_o + i] & (~mark & 18446744073709551615)

def gsl_linalg_LU_decomp(A, p, signum):
    M = A.size1
    if p.size != M:
        gsl_error('permutation length must match matrix size1', 19)
        return 19
    else:
        N = A.size2
        minMN = M if M < N else N
        ipiv = p.data
        AL = gsl_matrix_submatrix(A, 0, 0, M, minMN)
        status = LU_decomp_L3(AL.matrix, ipiv)
        if M < N:
            AR = gsl_matrix_submatrix(A, 0, M, M, N - M & 18446744073709551615)
            apply_pivots(AR.matrix, ipiv, minMN)
            gsl_blas_dtrsm(141, 122, 111, 132, 1.0, AL.matrix, AR.matrix)
        lu_pivots_to_permutation(p, minMN, signum)
        return status

def LU_decomp_L2(A, ipiv):
    ipiv_b, ipiv_o = ipiv or _N
    status = 0
    M = A.size1
    N = A.size2
    minMN = M if M < N else N
    for j in range(minMN):
        v = gsl_matrix_subcolumn(A, j, j, M - j & 18446744073709551615)
        j_pivot = j + gsl_blas_idamax(v.vector)
        Ajpj = A.data[0][A.data[1] + j_pivot * A.tda + j]
        v1 = _gsl_vector_view()
        v2 = _gsl_vector_view()
        ipiv_b[ipiv_o + j] = j_pivot
        if Ajpj != 0.0:
            if j_pivot != j:
                v1 = gsl_matrix_row(A, j)
                v2 = gsl_matrix_row(A, j_pivot)
                gsl_blas_dswap(v1.vector, v2.vector)
            if j < M - 1 & 18446744073709551615:
                Ajj = A.data[0][A.data[1] + j * A.tda + j]
                if abs(Ajj) >= 2.2250738585072014e-308:
                    v1 = gsl_matrix_subcolumn(A, j, j + 1, M - j - 1 & 18446744073709551615)
                    gsl_blas_dscal(1.0 / Ajj if Ajj else _fdiv(1.0, Ajj), v1.vector)
                else:
                    for i in range(1, M - j & 18446744073709551615):
                        ptr = gsl_matrix_ptr(A, j + i, j)
                        ptr[0][ptr[1]] = ptr[0][ptr[1]] / Ajj if Ajj else _fdiv(ptr[0][ptr[1]], Ajj)
        elif status == 0:
            status = j + 1
        if j < minMN - 1 & 18446744073709551615:
            A22 = gsl_matrix_submatrix(A, j + 1, j + 1, M - j - 1 & 18446744073709551615, N - j - 1 & 18446744073709551615)
            v1 = gsl_matrix_subcolumn(A, j, j + 1, M - j - 1 & 18446744073709551615)
            v2 = gsl_matrix_subrow(A, j, j + 1, N - j - 1 & 18446744073709551615)
            gsl_blas_dger(-1.0, v1.vector, v2.vector, A22.matrix)
    return status

def LU_decomp_L3(A, ipiv):
    M = A.size1
    N = A.size2
    if M < N:
        gsl_error('matrix must have M >= N', 19)
        return 19
    elif N <= 24:
        return LU_decomp_L2(A, ipiv)
    else:
        N1 = (N + 8) // 16 * 8 if N >= 16 else N // 2
        N2 = N - N1 & 18446744073709551615
        M2 = M - N1 & 18446744073709551615
        A11 = gsl_matrix_submatrix(A, 0, 0, N1, N1)
        A12 = gsl_matrix_submatrix(A, 0, N1, N1, N2)
        A21 = gsl_matrix_submatrix(A, N1, 0, M2, N1)
        A22 = gsl_matrix_submatrix(A, N1, N1, M2, N2)
        AL = gsl_matrix_submatrix(A, 0, 0, M, N1)
        AR = gsl_matrix_submatrix(A, 0, N1, M, N2)
        ipiv1 = ipiv
        ipiv2 = (ipiv[0], ipiv[1] + N1)
        ipiv2_b, ipiv2_o = ipiv2 or _N
        status = LU_decomp_L3(AL.matrix, ipiv1)
        apply_pivots(AR.matrix, ipiv1, N1)
        gsl_blas_dtrsm(141, 122, 111, 132, 1.0, A11.matrix, A12.matrix)
        gsl_blas_dgemm(111, 111, -1.0, A21.matrix, A12.matrix, 1.0, A22.matrix)
        status2 = LU_decomp_L3(A22.matrix, ipiv2)
        if status == 0 and status2 > 0:
            status = status2 + N1
        apply_pivots(A21.matrix, ipiv2, N2)
        for i in range(N2):
            ipiv2_b[ipiv2_o + i] += N1
        return status

def gsl_linalg_LU_solve(LU, p, b, x):
    if LU.size1 != LU.size2:
        gsl_error('LU matrix must be square', 20)
        return 20
    elif LU.size1 != p.size:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    elif LU.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LU.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif singular(LU):
        gsl_error('matrix is singular', 1)
        return 1
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_LU_svx(LU, p, x)
        return status

def gsl_linalg_LU_svx(LU, p, x):
    if LU.size1 != LU.size2:
        gsl_error('LU matrix must be square', 20)
        return 20
    elif LU.size1 != p.size:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    elif LU.size1 != x.size:
        gsl_error('matrix size must match solution/rhs size', 19)
        return 19
    elif singular(LU):
        gsl_error('matrix is singular', 1)
        return 1
    else:
        gsl_permute_vector(p, x)
        gsl_blas_dtrsv(122, 111, 132, LU, x)
        gsl_blas_dtrsv(121, 111, 131, LU, x)
        return 0

def gsl_linalg_LU_refine(A, LU, p, b, x, work):
    if A.size1 != A.size2:
        gsl_error('matrix a must be square', 20)
        return 20
    elif LU.size1 != LU.size2:
        gsl_error('LU matrix must be square', 20)
        return 20
    elif A.size1 != LU.size2:
        gsl_error('LU matrix must be decomposition of a', 20)
        return 20
    elif LU.size1 != p.size:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    elif LU.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LU.size1 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif LU.size1 != work.size:
        gsl_error('matrix size must match workspace size', 19)
        return 19
    elif singular(LU):
        gsl_error('matrix is singular', 1)
        return 1
    else:
        gsl_vector_memcpy(work, b)
        gsl_blas_dgemv(111, 1.0, A, x, -1.0, work)
        status = gsl_linalg_LU_svx(LU, p, work)
        gsl_blas_daxpy(-1.0, work, x)
        return status

def gsl_linalg_LU_invert(LU, p, inverse):
    if LU.size1 != LU.size2:
        gsl_error('LU matrix must be square', 20)
        return 20
    elif LU.size1 != p.size:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    elif inverse.size1 != LU.size1 or inverse.size2 != LU.size2:
        gsl_error('inverse matrix must match LU matrix dimensions', 19)
        return 19
    else:
        gsl_matrix_memcpy(inverse, LU)
        return gsl_linalg_LU_invx(inverse, p)

def gsl_linalg_LU_invx(LU, p):
    if LU.size1 != LU.size2:
        gsl_error('LU matrix must be square', 20)
        return 20
    elif LU.size1 != p.size:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    elif singular(LU):
        gsl_error('matrix is singular', 1)
        return 1
    else:
        N = LU.size1
        status = gsl_linalg_tri_invert(121, 131, LU)
        if status:
            return status
        status = gsl_linalg_tri_invert(122, 132, LU)
        if status:
            return status
        status = gsl_linalg_tri_UL(LU)
        if status:
            return status
        for i in range(N):
            v = gsl_matrix_row(LU, i)
            gsl_permute_vector_inverse(p, v.vector)
        return 0

def gsl_linalg_LU_det(LU, signum):
    n = LU.size1
    det = float(signum)
    for i in range(n):
        det *= LU.data[0][LU.data[1] + i * LU.tda + i]
    return det

def gsl_linalg_LU_lndet(LU):
    n = LU.size1
    lndet = 0.0
    for i in range(n):
        lndet += _log(abs(LU.data[0][LU.data[1] + i * LU.tda + i]))
    return lndet

def gsl_linalg_LU_sgndet(LU, signum):
    n = LU.size1
    s = signum
    for i in range(n):
        u = LU.data[0][LU.data[1] + i * LU.tda + i]
        if u < 0.0:
            s *= -1
        elif u == 0.0:
            s = 0
            break
    return s

def singular(LU):
    n = LU.size1
    for i in range(n):
        u = LU.data[0][LU.data[1] + i * LU.tda + i]
        if u == 0.0:
            return 1
    return 0

def apply_pivots(A, ipiv, npiv):
    ipiv_b, ipiv_o = ipiv or _N
    if A.size1 < npiv:
        gsl_error('matrix does not match pivot vector', 19)
        return 19
    else:
        for i in range(npiv):
            pi = ipiv_b[ipiv_o + i]
            if i != pi:
                v1 = gsl_matrix_row(A, i)
                v2 = gsl_matrix_row(A, pi)
                gsl_blas_dswap(v1.vector, v2.vector)
        return 0
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dgemm, gsl_blas_dgemv, gsl_blas_dger, gsl_blas_dscal, gsl_blas_dswap, gsl_blas_dtrsm, gsl_blas_dtrsv, gsl_blas_idamax
from .._err import gsl_error
from ..linalg.trimult import gsl_linalg_tri_UL
from ..linalg.invtri import gsl_linalg_tri_invert
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.rowcol import gsl_matrix_row, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.submatrix import gsl_matrix_submatrix
from ..permutation.permute import gsl_permute_vector, gsl_permute_vector_inverse
from ..vector.copy import gsl_vector_memcpy
