"""Translated from linalg/pcholesky.c of the GNU Scientific Library 2.9.
Copyright (C) 2016 Patrick Alken
GNU General Public License, version 3 or later.
"""
from .._rt import _Struct, _fdiv, _ps, _sqrt
from .._types import _gsl_vector_view

class pcholesky_params(_Struct):
    __slots__ = ('LDLT', 'perm')

    def __init__(self, LDLT=None, perm=None):
        self.LDLT = LDLT
        self.perm = perm

    def copy(self):
        return pcholesky_params(self.LDLT, self.perm)

def cholesky_swap_rowcol(A, i, j):
    if i != j:
        N = A.size1
        if i < j:
            ii = i
            jj = j
        else:
            ii = j
            jj = i
        for k in range(ii):
            Aik = gsl_matrix_ptr(A, ii, k)
            Ajk = gsl_matrix_ptr(A, jj, k)
            tmp = Ajk[0][Ajk[1]]
            Ajk[0][Ajk[1]] = Aik[0][Aik[1]]
            Aik[0][Aik[1]] = tmp
        for k in range(ii + 1, jj):
            Ajk = gsl_matrix_ptr(A, jj, k)
            Aki = gsl_matrix_ptr(A, k, ii)
            tmp = Aki[0][Aki[1]]
            Aki[0][Aki[1]] = Ajk[0][Ajk[1]]
            Ajk[0][Ajk[1]] = tmp
        for k in range(jj + 1, N):
            Aki = gsl_matrix_ptr(A, k, ii)
            Akj = gsl_matrix_ptr(A, k, jj)
            tmp = Akj[0][Akj[1]]
            Akj[0][Akj[1]] = Aki[0][Aki[1]]
            Aki[0][Aki[1]] = tmp
        Aii = gsl_matrix_ptr(A, ii, ii)
        Ajj = gsl_matrix_ptr(A, jj, jj)
        tmp = Ajj[0][Ajj[1]]
        Ajj[0][Ajj[1]] = Aii[0][Aii[1]]
        Aii[0][Aii[1]] = tmp
    return 0

def pcholesky_decomp(copy_uplo, A, p):
    N = A.size1
    if N != A.size2:
        gsl_error('LDLT decomposition requires square matrix', 20)
        return 20
    elif p.size != N:
        gsl_error('permutation length must match matrix size', 19)
        return 19
    else:
        diag = gsl_matrix_diagonal(A)
        if copy_uplo:
            gsl_matrix_transpose_tricpy(122, 132, A, A)
        gsl_permutation_init(p)
        for k in range(N):
            w = _gsl_vector_view()
            w = gsl_vector_subvector(diag.vector, k, N - k & 18446744073709551615)
            j = gsl_vector_max_index(w.vector) + k
            gsl_permutation_swap(p, k, j)
            cholesky_swap_rowcol(A, k, j)
            if k < N - 1 & 18446744073709551615:
                alpha = A.data[0][A.data[1] + k * A.tda + k]
                alphainv = 1.0 / alpha if alpha else _fdiv(1.0, alpha)
                v = gsl_matrix_subcolumn(A, k, k + 1, N - k - 1 & 18446744073709551615)
                m = gsl_matrix_submatrix(A, k + 1, k + 1, N - k - 1 & 18446744073709551615, N - k - 1 & 18446744073709551615)
                gsl_blas_dsyr(122, -alphainv, v.vector, m.matrix)
                gsl_vector_scale(v.vector, alphainv)
        return 0

def gsl_linalg_pcholesky_decomp(A, p):
    status = pcholesky_decomp(1, A, p)
    return status

def gsl_linalg_pcholesky_solve(LDLT, p, b, x):
    if LDLT.size1 != LDLT.size2:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif LDLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LDLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_pcholesky_svx(LDLT, p, x)
        return status

def gsl_linalg_pcholesky_svx(LDLT, p, x):
    if LDLT.size1 != LDLT.size2:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif LDLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        D = gsl_matrix_const_diagonal(LDLT)
        gsl_permute_vector(p, x)
        gsl_blas_dtrsv(122, 111, 132, LDLT, x)
        gsl_vector_div(x, D.vector)
        gsl_blas_dtrsv(122, 112, 132, LDLT, x)
        gsl_permute_vector_inverse(p, x)
        return 0

def gsl_linalg_pcholesky_decomp2(A, p, S):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('cholesky decomposition requires square matrix', 20)
        return 20
    elif N != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif N != S.size:
        gsl_error('S must have length N', 19)
        return 19
    else:
        gsl_matrix_transpose_tricpy(122, 132, A, A)
        status = gsl_linalg_cholesky_scale(A, S)
        if status:
            return status
        status = gsl_linalg_cholesky_scale_apply(A, S)
        if status:
            return status
        status = pcholesky_decomp(0, A, p)
        if status:
            return status
        return 0

def gsl_linalg_pcholesky_solve2(LDLT, p, S, b, x):
    if LDLT.size1 != LDLT.size2:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif LDLT.size1 != S.size:
        gsl_error('matrix size must match S', 19)
        return 19
    elif LDLT.size1 != b.size:
        gsl_error('matrix size must match b size', 19)
        return 19
    elif LDLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_memcpy(x, b)
        status = gsl_linalg_pcholesky_svx2(LDLT, p, S, x)
        return status

def gsl_linalg_pcholesky_svx2(LDLT, p, S, x):
    if LDLT.size1 != LDLT.size2:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif LDLT.size1 != S.size:
        gsl_error('matrix size must match S', 19)
        return 19
    elif LDLT.size2 != x.size:
        gsl_error('matrix size must match solution size', 19)
        return 19
    else:
        gsl_vector_mul(x, S)
        status = gsl_linalg_pcholesky_svx(LDLT, p, x)
        if status:
            return status
        gsl_vector_mul(x, S)
        return 0

def gsl_linalg_pcholesky_invert(LDLT, p, Ainv):
    M = LDLT.size1
    N = LDLT.size2
    if M != N:
        gsl_error('LDLT matrix must be square', 20)
        return 20
    elif LDLT.size1 != p.size:
        gsl_error('matrix size must match permutation size', 19)
        return 19
    elif Ainv.size1 != Ainv.size2:
        gsl_error('Ainv matrix must be square', 20)
        return 20
    elif Ainv.size1 != M:
        gsl_error('Ainv matrix has wrong dimensions', 19)
        return 19
    else:
        gsl_matrix_memcpy(Ainv, LDLT)
        gsl_linalg_tri_invert(122, 132, Ainv)
        for i in range(N):
            di = LDLT.data[0][LDLT.data[1] + i * LDLT.tda + i]
            invsqrt_di = _fdiv(1.0, _sqrt(di))
            if i > 0:
                v = gsl_matrix_subrow(Ainv, i, 0, i)
                gsl_blas_dscal(invsqrt_di, v.vector)
            gsl_matrix_set(Ainv, i, i, invsqrt_di)
        gsl_linalg_tri_LTL(Ainv)
        gsl_matrix_transpose_tricpy(122, 132, Ainv, Ainv)
        for i in range(N):
            v = gsl_matrix_row(Ainv, i)
            gsl_permute_vector_inverse(p, v.vector)
        for i in range(N):
            v = gsl_matrix_column(Ainv, i)
            gsl_permute_vector_inverse(p, v.vector)
        return 0

def gsl_linalg_pcholesky_rcond(LDLT, p, rcond, work):
    M = LDLT.size1
    N = LDLT.size2
    if M != N:
        gsl_error('cholesky matrix must be square', 20)
        return 20
    elif work.size != 3 * N:
        gsl_error('work vector must have length 3*N', 19)
        return 19
    else:
        Anorm = cholesky_LDLT_norm1(LDLT, p, work)
        Ainvnorm = [0.0]
        params = pcholesky_params()
        rcond[0][rcond[1]] = 0.0
        if Anorm == 0.0:
            return 0
        params.LDLT = LDLT
        params.perm = p
        status = gsl_linalg_invnorm1(N, cholesky_LDLT_Ainv, params, (Ainvnorm, 0), work)
        if status:
            return status
        if Ainvnorm[0] != 0.0:
            rcond[0][rcond[1]] = (1.0 / Anorm if Anorm else _fdiv(1.0, Anorm)) / Ainvnorm[0] if Ainvnorm[0] else _fdiv(1.0 / Anorm if Anorm else _fdiv(1.0, Anorm), Ainvnorm[0])
        return 0

def cholesky_LDLT_norm1(LDLT, p, work):
    N = LDLT.size1
    D = gsl_matrix_const_diagonal(LDLT)
    diagA = gsl_vector_subvector(work, N, N)
    max_ = 0.0
    for j in range(N):
        Ajj = D.vector.data[0][D.vector.data[1] + j * D.vector.stride]
        for i in range(j):
            Di = D.vector.data[0][D.vector.data[1] + i * D.vector.stride]
            Lji = LDLT.data[0][LDLT.data[1] + j * LDLT.tda + i]
            Ajj += Di * Lji * Lji
        gsl_vector_set(diagA.vector, j, Ajj)
    gsl_permute_vector_inverse(p, diagA.vector)
    for j in range(N):
        sum = 0.0
        Ajj = diagA.vector.data[0][diagA.vector.data[1] + j * diagA.vector.stride]
        for i in range(j):
            wi = gsl_vector_ptr(work, i)
            Aij = LDLT.data[0][LDLT.data[1] + i * LDLT.tda + j]
            absAij = abs(Aij)
            sum += absAij
            wi[0][wi[1]] += absAij
        gsl_vector_set(work, j, sum + abs(Ajj))
    for i in range(N):
        wi_1 = work.data[0][work.data[1] + i * work.stride]
        max_ = max_ if max_ > wi_1 else wi_1
    return max_

def cholesky_LDLT_Ainv(TransA, x, params):
    par = _ps(params, pcholesky_params)
    status = gsl_linalg_pcholesky_svx(par.LDLT, par.perm, x)
    return status
from ..blas.blas import gsl_blas_dscal, gsl_blas_dsyr, gsl_blas_dtrsv
from .._err import gsl_error
from ..linalg.cholesky import gsl_linalg_cholesky_scale, gsl_linalg_cholesky_scale_apply
from ..linalg.condest import gsl_linalg_invnorm1
from ..linalg.trimult import gsl_linalg_tri_LTL
from ..linalg.invtri import gsl_linalg_tri_invert
from ..matrix.rowcol import gsl_matrix_column, gsl_matrix_const_diagonal, gsl_matrix_diagonal, gsl_matrix_row, gsl_matrix_subcolumn, gsl_matrix_subrow
from ..matrix.matrix import gsl_matrix_get, gsl_matrix_ptr, gsl_matrix_set
from ..matrix.copy import gsl_matrix_memcpy
from ..matrix.submatrix import gsl_matrix_submatrix
from ..matrix.swap import gsl_matrix_transpose_tricpy
from ..permutation.init import gsl_permutation_init
from ..permutation.permutation import gsl_permutation_swap
from ..permutation.permute import gsl_permute_vector, gsl_permute_vector_inverse
from ..vector.oper import gsl_vector_div, gsl_vector_mul, gsl_vector_scale
from ..vector.vector import gsl_vector_get, gsl_vector_ptr, gsl_vector_set
from ..vector.minmax import gsl_vector_max_index
from ..vector.copy import gsl_vector_memcpy
from ..vector.subvector import gsl_vector_subvector
