"""Translated from linalg/lu_band.c of the GNU Scientific Library 2.9.
Copyright (C) 2020 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _fdiv
from .._types import _gsl_vector_view

def gsl_linalg_LU_band_decomp(M, lb, ub, AB, piv):
    N = AB.size1
    minMN = M if M < N else N
    if lb >= M:
        gsl_error('lower bandwidth must be less than M', 1)
        return 1
    elif ub >= N:
        gsl_error('upper bandwidth must be less than N', 1)
        return 1
    elif AB.size2 != 2 * lb + ub + 1:
        gsl_error('matrix size inconsistent with bandwidths', 19)
        return 19
    elif piv.size != minMN:
        gsl_error('pivot vector must have length MIN(M,N)', 19)
        return 19
    else:
        status = LU_band_decomp_L2(M, lb, ub, AB, piv)
        return status

def gsl_linalg_LU_band_solve(lb, ub, LUB, piv, b, x):
    N = LUB.size1
    if N != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    elif N != b.size:
        gsl_error('matrix size must match rhs size', 19)
        return 19
    elif lb >= N:
        gsl_error('lower bandwidth must be less than N', 1)
        return 1
    elif ub >= N:
        gsl_error('upper bandwidth must be less than N', 1)
        return 1
    elif LUB.size2 != 2 * lb + ub + 1:
        gsl_error('matrix size inconsistent with bandwidths', 19)
        return 19
    elif piv.size != N:
        gsl_error('pivot vector must have length N', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_LU_band_svx(lb, ub, LUB, piv, x)
        return status

def gsl_linalg_LU_band_svx(lb, ub, LUB, piv, x):
    N = LUB.size1
    if N != x.size:
        gsl_error('matrix size must match solution/rhs size', 19)
        return 19
    elif lb >= N:
        gsl_error('lower bandwidth must be less than N', 1)
        return 1
    elif ub >= N:
        gsl_error('upper bandwidth must be less than N', 1)
        return 1
    elif LUB.size2 != 2 * lb + ub + 1:
        gsl_error('matrix size inconsistent with bandwidths', 19)
        return 19
    elif piv.size != N:
        gsl_error('pivot vector must have length N', 19)
        return 19
    else:
        if lb > 0:
            for j in range(N - 1 & 18446744073709551615):
                pj = gsl_vector_uint_get(piv, j)
                xj = gsl_vector_ptr(x, j)
                lm = lb if lb < N - j - 1 & 18446744073709551615 else N - j - 1 & 18446744073709551615
                xv = gsl_vector_subvector(x, j + 1, lm)
                yv = gsl_matrix_const_subrow(LUB, j, lb + ub + 1, lm)
                if j != pj:
                    xl = x.data[0][x.data[1] + pj * x.stride]
                    gsl_vector_set(x, pj, xj[0][xj[1]])
                    xj[0][xj[1]] = xl
                gsl_blas_daxpy(-xj[0][xj[1]], yv.vector, xv.vector)
        cblas_dtbsv(102, 121, 111, 131, N, lb + ub, LUB.data, LUB.tda, x.data, x.stride)
        return 0

def gsl_linalg_LU_band_unpack(M, lb, ub, LUB, piv, L, U):
    N = LUB.size1
    minMN = M if M < N else N
    if ub >= N:
        gsl_error('upper bandwidth must be < N', 1)
        return 1
    elif lb >= M:
        gsl_error('lower bandwidth must be < M', 1)
        return 1
    elif LUB.size2 != 2 * lb + ub + 1:
        gsl_error('matrix size inconsistent with bandwidths', 19)
        return 19
    elif piv.size != minMN:
        gsl_error('pivot vector must have length MIN(M,N)', 19)
        return 19
    elif L.size1 != M or L.size2 != minMN:
        gsl_error('L matrix has wrong dimensions', 19)
        return 19
    elif U.size1 != minMN or U.size2 != N:
        gsl_error('U matrix has wrong dimensions', 19)
        return 19
    else:
        ub_U = lb + ub
        gsl_matrix_set_identity(L)
        gsl_matrix_set_zero(U)
        if lb > 0:
            jstart = minMN if M > N else minMN - 1 & 18446744073709551615
            for j_1 in range(jstart - 1, -1, -1):
                pj = gsl_vector_uint_get(piv, j_1)
                lm = lb if lb < M - j_1 - 1 & 18446744073709551615 else M - j_1 - 1 & 18446744073709551615
                xv = gsl_matrix_const_subrow(LUB, j_1, lb + ub + 1, lm)
                yv = gsl_matrix_const_subrow(L, j_1, 0, minMN)
                m = gsl_matrix_submatrix(L, j_1 + 1, 0, lm, minMN)
                gsl_blas_dger(1.0, xv.vector, yv.vector, m.matrix)
                if j_1 != pj:
                    Lj = gsl_matrix_row(L, j_1)
                    Lpj = gsl_matrix_row(L, pj)
                    gsl_blas_dswap(Lj.vector, Lpj.vector)
        for j in range((ub_U if ub_U < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615) + 1):
            src = gsl_matrix_const_subcolumn(LUB, ub_U - j & 18446744073709551615, j, M if M < N - j & 18446744073709551615 else N - j & 18446744073709551615)
            dest = gsl_matrix_superdiagonal(U, j)
            gsl_vector_memcpy(dest.vector, src.vector)
        return 0

def LU_band_decomp_L2(M, lb, ub, AB, ipiv):
    N = AB.size1
    minMN = M if M < N else N
    if ipiv.size != minMN:
        gsl_error('ipiv length must equal MIN(M,N)', 19)
        return 19
    elif lb >= M:
        gsl_error('lower bandwidth must be less than M', 1)
        return 1
    elif ub >= N:
        gsl_error('upper bandwidth must be less than N', 1)
        return 1
    elif AB.size2 != 2 * lb + ub + 1:
        gsl_error('matrix size inconsistent with bandwidths', 19)
        return 19
    else:
        ub_U = lb + ub
        ldab = AB.size2
        ju = 0
        if lb > 0:
            m = gsl_matrix_submatrix(AB, 0, 0, N, lb)
            gsl_matrix_set_zero(m.matrix)
        for j in range(minMN):
            lbj = lb if lb < M - j - 1 & 18446744073709551615 else M - j - 1 & 18446744073709551615
            x = gsl_matrix_subrow(AB, j, ub_U, lbj + 1)
            y = _gsl_vector_view()
            j_pivot = gsl_blas_idamax(x.vector)
            gsl_vector_uint_set(ipiv, j, j + j_pivot)
            ptr = gsl_matrix_ptr(AB, j, ub_U + j_pivot)
            if ptr[0][ptr[1]] != 0.0:
                ju = ju if ju > (j + ub + j_pivot if j + ub + j_pivot < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615) else j + ub + j_pivot if j + ub + j_pivot < N - 1 & 18446744073709551615 else N - 1 & 18446744073709551615
            if j_pivot != 0:
                x = gsl_vector_view_array_with_stride(ptr, ldab - 1 & 18446744073709551615, ju - j + 1 & 18446744073709551615)
                ptr2 = gsl_matrix_ptr(AB, j, ub_U)
                y = gsl_vector_view_array_with_stride(ptr2, ldab - 1 & 18446744073709551615, ju - j + 1 & 18446744073709551615)
                gsl_blas_dswap(x.vector, y.vector)
            if lbj > 0:
                tmp = AB.data[0][AB.data[1] + j * AB.tda + ub_U]
                x = gsl_matrix_subrow(AB, j, ub_U + 1, lbj)
                gsl_blas_dscal(1.0 / tmp if tmp else _fdiv(1.0, tmp), x.vector)
                if ju > j:
                    m = gsl_matrix_submatrix(AB, j + 1, ub_U, ju - j & 18446744073709551615, lbj)
                    ptr = gsl_matrix_ptr(AB, j + 1, ub_U - 1 & 18446744073709551615)
                    y = gsl_vector_view_array_with_stride(ptr, ldab - 1 & 18446744073709551615, ju - j & 18446744073709551615)
                    m.matrix.tda = ldab - 1 & 18446744073709551615
                    gsl_blas_dger(-1.0, y.vector, x.vector, m.matrix)
        return 0
from ..cblas.dtbsv import cblas_dtbsv
from ..blas.blas import gsl_blas_daxpy, gsl_blas_dger, gsl_blas_dscal, gsl_blas_dswap, gsl_blas_idamax
from .._err import gsl_error
from ..matrix.rowcol import gsl_matrix_const_subcolumn, gsl_matrix_const_subrow, gsl_matrix_row, gsl_matrix_subrow, gsl_matrix_superdiagonal
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr
from ..matrix.init import gsl_matrix_set_identity, gsl_matrix_set_zero
from ..matrix.submatrix import gsl_matrix_submatrix
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set, gsl_vector_uint_get, gsl_vector_uint_set
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
from ..vector.view import gsl_vector_view_array_with_stride
