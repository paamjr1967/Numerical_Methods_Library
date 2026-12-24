"""Translated from linalg/luc.c of the GNU Scientific Library 2.9.
Copyright (C) 2001, 2007, 2009 Brian Gough
Copyright (C) 2019, 2021 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _log
from .._types import _gsl_vector_complex_view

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

def gsl_linalg_complex_LU_decomp(A, p, signum):
    M = A.size1
    if p.size != M:
        gsl_error('permutation length must match matrix size1', 19)
        return 19
    else:
        N = A.size2
        minMN = M if M < N else N
        ipiv = p.data
        AL = gsl_matrix_complex_submatrix(A, 0, 0, M, minMN)
        status = LU_decomp_L3(AL.matrix, ipiv)
        if M < N:
            AR = gsl_matrix_complex_submatrix(A, 0, M, M, N - M & 18446744073709551615)
            apply_pivots(AR.matrix, ipiv, minMN)
            gsl_blas_ztrsm(141, 122, 111, 132, gsl_complex_rect(1.0, 0.0), AL.matrix, AR.matrix)
        lu_pivots_to_permutation(p, minMN, signum)
        return status

def LU_decomp_L2(A, ipiv):
    ipiv_b, ipiv_o = ipiv or _N
    status = 0
    M = A.size1
    N = A.size2
    minMN = M if M < N else N
    for j in range(minMN):
        v = gsl_matrix_complex_subcolumn(A, j, j, M - j & 18446744073709551615)
        j_pivot = j + gsl_blas_izamax(v.vector)
        Ajpj = gsl_matrix_complex_get(A, j_pivot, j)
        v1 = _gsl_vector_complex_view()
        v2 = _gsl_vector_complex_view()
        ipiv_b[ipiv_o + j] = j_pivot
        if Ajpj[0] != 0.0 or Ajpj[1] != 0.0:
            if j_pivot != j:
                v1 = gsl_matrix_complex_row(A, j)
                v2 = gsl_matrix_complex_row(A, j_pivot)
                gsl_blas_zswap(v1.vector, v2.vector)
            if j < M - 1 & 18446744073709551615:
                Ajj = gsl_matrix_complex_get(A, j, j)
                Ajjinv = gsl_complex_inverse(Ajj)
                if gsl_complex_abs(Ajj) >= 2.2250738585072014e-308:
                    v1 = gsl_matrix_complex_subcolumn(A, j, j + 1, M - j - 1 & 18446744073709551615)
                    gsl_blas_zscal(Ajjinv, v1.vector)
                else:
                    for i in range(1, M - j & 18446744073709551615):
                        ptr = gsl_matrix_complex_ptr(A, j + i, j)
                        ptr[0][ptr[1]:ptr[1] + 2] = gsl_complex_mul(ptr[0][ptr[1]:ptr[1] + 2], Ajjinv)
        elif status == 0:
            status = j + 1
        if j < minMN - 1 & 18446744073709551615:
            A22 = gsl_matrix_complex_submatrix(A, j + 1, j + 1, M - j - 1 & 18446744073709551615, N - j - 1 & 18446744073709551615)
            v1 = gsl_matrix_complex_subcolumn(A, j, j + 1, M - j - 1 & 18446744073709551615)
            v2 = gsl_matrix_complex_subrow(A, j, j + 1, N - j - 1 & 18446744073709551615)
            gsl_blas_zgeru(gsl_complex_rect(-1.0, 0.0), v1.vector, v2.vector, A22.matrix)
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
        N1 = (N + 4) // 8 * 4 if N >= 8 else N // 2
        N2 = N - N1 & 18446744073709551615
        M2 = M - N1 & 18446744073709551615
        A11 = gsl_matrix_complex_submatrix(A, 0, 0, N1, N1)
        A12 = gsl_matrix_complex_submatrix(A, 0, N1, N1, N2)
        A21 = gsl_matrix_complex_submatrix(A, N1, 0, M2, N1)
        A22 = gsl_matrix_complex_submatrix(A, N1, N1, M2, N2)
        AL = gsl_matrix_complex_submatrix(A, 0, 0, M, N1)
        AR = gsl_matrix_complex_submatrix(A, 0, N1, M, N2)
        ipiv1 = ipiv
        ipiv2 = (ipiv[0], ipiv[1] + N1)
        ipiv2_b, ipiv2_o = ipiv2 or _N
        status = LU_decomp_L3(AL.matrix, ipiv1)
        apply_pivots(AR.matrix, ipiv1, N1)
        gsl_blas_ztrsm(141, 122, 111, 132, gsl_complex_rect(1.0, 0.0), A11.matrix, A12.matrix)
        gsl_blas_zgemm(111, 111, gsl_complex_rect(-1.0, 0.0), A21.matrix, A12.matrix, gsl_complex_rect(1.0, 0.0), A22.matrix)
        status2 = LU_decomp_L3(A22.matrix, ipiv2)
        if status == 0 and status2 > 0:
            status = status2 + N1
        apply_pivots(A21.matrix, ipiv2, N2)
        for i in range(N2):
            ipiv2_b[ipiv2_o + i] += N1
        return status

def gsl_linalg_complex_LU_solve(LU, p, b, x):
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
        gsl_vector_complex_memcpy(x, b)
        status = gsl_linalg_complex_LU_svx(LU, p, x)
        return status

def gsl_linalg_complex_LU_svx(LU, p, x):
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
        gsl_permute_vector_complex(p, x)
        gsl_blas_ztrsv(122, 111, 132, LU, x)
        gsl_blas_ztrsv(121, 111, 131, LU, x)
        return 0

def gsl_linalg_complex_LU_refine(A, LU, p, b, x, work):
    if A.size1 != A.size2:
        gsl_error('matrix a must be square', 20)
        return 20
    if LU.size1 != LU.size2:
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
        gsl_vector_complex_memcpy(work, b)
        one = gsl_complex_rect(1.0, 0.0)
        negone = gsl_complex_rect(-1.0, 0.0)
        gsl_blas_zgemv(111, one, A, x, negone, work)
        status = gsl_linalg_complex_LU_svx(LU, p, work)
        negone = gsl_complex_rect(-1.0, 0.0)
        gsl_blas_zaxpy(negone, work, x)
        return status

def gsl_linalg_complex_LU_invert(LU, p, inverse):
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
        gsl_matrix_complex_memcpy(inverse, LU)
        return gsl_linalg_complex_LU_invx(inverse, p)

def gsl_linalg_complex_LU_invx(LU, p):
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
        status = gsl_linalg_complex_tri_invert(121, 131, LU)
        if status:
            return status
        status = gsl_linalg_complex_tri_invert(122, 132, LU)
        if status:
            return status
        status = gsl_linalg_complex_tri_UL(LU)
        if status:
            return status
        for i in range(N):
            v = gsl_matrix_complex_row(LU, i)
            gsl_permute_vector_complex_inverse(p, v.vector)
        return 0

def gsl_linalg_complex_LU_det(LU, signum):
    n = LU.size1
    det = gsl_complex_rect(float(signum), 0.0)
    for i in range(n):
        zi = gsl_matrix_complex_get(LU, i, i)
        det = gsl_complex_mul(det, zi)
    return det

def gsl_linalg_complex_LU_lndet(LU):
    n = LU.size1
    lndet = 0.0
    for i in range(n):
        z = gsl_matrix_complex_get(LU, i, i)
        lndet += _log(gsl_complex_abs(z))
    return lndet

def gsl_linalg_complex_LU_sgndet(LU, signum):
    n = LU.size1
    phase = gsl_complex_rect(float(signum), 0.0)
    for i in range(n):
        z = gsl_matrix_complex_get(LU, i, i)
        r = gsl_complex_abs(z)
        if r == 0.0:
            phase = gsl_complex_rect(0.0, 0.0)
            break
        else:
            z = gsl_complex_div_real(z, r)
            phase = gsl_complex_mul(phase, z)
    return phase

def singular(LU):
    n = LU.size1
    for i in range(n):
        u = gsl_matrix_complex_get(LU, i, i)
        if u[0] == 0.0 and u[1] == 0.0:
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
                v1 = gsl_matrix_complex_row(A, i)
                v2 = gsl_matrix_complex_row(A, pi)
                gsl_blas_zswap(v1.vector, v2.vector)
        return 0
from ..blas.blas import gsl_blas_izamax, gsl_blas_zaxpy, gsl_blas_zgemm, gsl_blas_zgemv, gsl_blas_zgeru, gsl_blas_zscal, gsl_blas_zswap, gsl_blas_ztrsm, gsl_blas_ztrsv
from ..complex.math import gsl_complex_abs, gsl_complex_div_real, gsl_complex_inverse, gsl_complex_mul
from ..complex.inline import gsl_complex_rect
from .._err import gsl_error
from ..linalg.trimult_complex import gsl_linalg_complex_tri_UL
from ..linalg.invtri_complex import gsl_linalg_complex_tri_invert
from ..matrix.matrix import gsl_matrix_complex_get, gsl_matrix_complex_ptr
from ..matrix.copy import gsl_matrix_complex_memcpy
from ..matrix.rowcol import gsl_matrix_complex_row, gsl_matrix_complex_subcolumn, gsl_matrix_complex_subrow
from ..matrix.submatrix import gsl_matrix_complex_submatrix
from ..permutation.permute import gsl_permute_vector_complex, gsl_permute_vector_complex_inverse
from ..vector.copy import gsl_vector_complex_memcpy
