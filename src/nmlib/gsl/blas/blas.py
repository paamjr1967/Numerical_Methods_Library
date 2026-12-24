"""Translated from blas/blas.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000, 2001, 2009 Gerard Jungman & Brian
GNU General Public License, version 3 or later.
"""

def gsl_blas_ddot(X, Y, result):
    if X.size == Y.size:
        result[0][result[1]] = cblas_ddot(X.size, X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zdotu(X, Y, dotu):
    if X.size == Y.size:
        cblas_zdotu_sub(X.size, X.data, X.stride, Y.data, Y.stride, (dotu[0], dotu[1]))
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zdotc(X, Y, dotc):
    if X.size == Y.size:
        cblas_zdotc_sub(X.size, X.data, X.stride, Y.data, Y.stride, (dotc[0], dotc[1]))
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_dnrm2(X):
    return cblas_dnrm2(X.size, X.data, X.stride)

def gsl_blas_dznrm2(X):
    return cblas_dznrm2(X.size, X.data, X.stride)

def gsl_blas_dasum(X):
    return cblas_dasum(X.size, X.data, X.stride)

def gsl_blas_dzasum(X):
    return cblas_dzasum(X.size, X.data, X.stride)

def gsl_blas_idamax(X):
    return cblas_idamax(X.size, X.data, X.stride)

def gsl_blas_izamax(X):
    return cblas_izamax(X.size, X.data, X.stride)

def gsl_blas_dswap(X, Y):
    if X.size == Y.size:
        cblas_dswap(X.size, X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zswap(X, Y):
    if X.size == Y.size:
        cblas_zswap(X.size, X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_dcopy(X, Y):
    if X.size == Y.size:
        cblas_dcopy(X.size, X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zcopy(X, Y):
    if X.size == Y.size:
        cblas_zcopy(X.size, X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_daxpy(alpha, X, Y):
    if X.size == Y.size:
        cblas_daxpy(X.size, alpha, X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zaxpy(alpha, X, Y):
    alpha = list(alpha)
    if X.size == Y.size:
        cblas_zaxpy(X.size, (alpha, 0), X.data, X.stride, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_drotg(a, b, c, s):
    cblas_drotg(a, b, c, s)
    return 0

def gsl_blas_drot(X, Y, c, s):
    if X.size == Y.size:
        cblas_drot(X.size, X.data, X.stride, Y.data, Y.stride, c, s)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_drotmg(d1, d2, b1, b2, P):
    cblas_drotmg(d1, d2, b1, b2, P)
    return 0

def gsl_blas_drotm(X, Y, P):
    if X.size == Y.size:
        cblas_drotm(X.size, X.data, X.stride, Y.data, Y.stride, P)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_dscal(alpha, X):
    cblas_dscal(X.size, alpha, X.data, X.stride)

def gsl_blas_zscal(alpha, X):
    alpha = list(alpha)
    cblas_zscal(X.size, (alpha, 0), X.data, X.stride)

def gsl_blas_zdscal(alpha, X):
    cblas_zdscal(X.size, alpha, X.data, X.stride)

def gsl_blas_dgemv(TransA, alpha, A, X, beta, Y):
    M = A.size1
    N = A.size2
    if (TransA == 111 and N == X.size) and M == Y.size or ((TransA == 112 and M == X.size) and N == Y.size):
        cblas_dgemv(101, TransA, M, N, alpha, A.data, A.tda, X.data, X.stride, beta, Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zgemv(TransA, alpha, A, X, beta, Y):
    alpha = list(alpha)
    beta = list(beta)
    M = A.size1
    N = A.size2
    if ((TransA == 111 and N == X.size) and M == Y.size or ((TransA == 112 and M == X.size) and N == Y.size)) or ((TransA == 113 and M == X.size) and N == Y.size):
        cblas_zgemv(101, TransA, M, N, (alpha, 0), A.data, A.tda, X.data, X.stride, (beta, 0), Y.data, Y.stride)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zhemv(Uplo, alpha, A, X, beta, Y):
    alpha = list(alpha)
    beta = list(beta)
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != X.size or N != Y.size:
        gsl_error('invalid length', 19)
        return 19
    cblas_zhemv(101, Uplo, N, (alpha, 0), A.data, A.tda, X.data, X.stride, (beta, 0), Y.data, Y.stride)
    return 0

def gsl_blas_dsymv(Uplo, alpha, A, X, beta, Y):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != X.size or N != Y.size:
        gsl_error('invalid length', 19)
        return 19
    cblas_dsymv(101, Uplo, N, alpha, A.data, A.tda, X.data, X.stride, beta, Y.data, Y.stride)
    return 0

def gsl_blas_dtrmv(Uplo, TransA, Diag, A, X):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != X.size:
        gsl_error('invalid length', 19)
        return 19
    cblas_dtrmv(101, Uplo, TransA, Diag, N, A.data, A.tda, X.data, X.stride)
    return 0

def gsl_blas_ztrmv(Uplo, TransA, Diag, A, X):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != X.size:
        gsl_error('invalid length', 19)
        return 19
    cblas_ztrmv(101, Uplo, TransA, Diag, N, A.data, A.tda, X.data, X.stride)
    return 0

def gsl_blas_dtrsv(Uplo, TransA, Diag, A, X):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != X.size:
        gsl_error('invalid length', 19)
        return 19
    cblas_dtrsv(101, Uplo, TransA, Diag, N, A.data, A.tda, X.data, X.stride)
    return 0

def gsl_blas_ztrsv(Uplo, TransA, Diag, A, X):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif N != X.size:
        gsl_error('invalid length', 19)
        return 19
    cblas_ztrsv(101, Uplo, TransA, Diag, N, A.data, A.tda, X.data, X.stride)
    return 0

def gsl_blas_dger(alpha, X, Y, A):
    M = A.size1
    N = A.size2
    if X.size == M and Y.size == N:
        cblas_dger(101, M, N, alpha, X.data, X.stride, Y.data, Y.stride, A.data, A.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zgeru(alpha, X, Y, A):
    alpha = list(alpha)
    M = A.size1
    N = A.size2
    if X.size == M and Y.size == N:
        cblas_zgeru(101, M, N, (alpha, 0), X.data, X.stride, Y.data, Y.stride, A.data, A.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zgerc(alpha, X, Y, A):
    alpha = list(alpha)
    M = A.size1
    N = A.size2
    if X.size == M and Y.size == N:
        cblas_zgerc(101, M, N, (alpha, 0), X.data, X.stride, Y.data, Y.stride, A.data, A.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zher(Uplo, alpha, X, A):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif X.size != N:
        gsl_error('invalid length', 19)
        return 19
    cblas_zher(101, Uplo, N, alpha, X.data, X.stride, A.data, A.tda)
    return 0

def gsl_blas_zher2(Uplo, alpha, X, Y, A):
    alpha = list(alpha)
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif X.size != N or Y.size != N:
        gsl_error('invalid length', 19)
        return 19
    cblas_zher2(101, Uplo, N, (alpha, 0), X.data, X.stride, Y.data, Y.stride, A.data, A.tda)
    return 0

def gsl_blas_dsyr(Uplo, alpha, X, A):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif X.size != N:
        gsl_error('invalid length', 19)
        return 19
    cblas_dsyr(101, Uplo, N, alpha, X.data, X.stride, A.data, A.tda)
    return 0

def gsl_blas_dsyr2(Uplo, alpha, X, Y, A):
    M = A.size1
    N = A.size2
    if M != N:
        gsl_error('matrix must be square', 20)
        return 20
    elif X.size != N or Y.size != N:
        gsl_error('invalid length', 19)
        return 19
    cblas_dsyr2(101, Uplo, N, alpha, X.data, X.stride, Y.data, Y.stride, A.data, A.tda)
    return 0

def gsl_blas_dgemm(TransA, TransB, alpha, A, B, beta, C):
    M = C.size1
    N = C.size2
    MA = A.size1 if TransA == 111 else A.size2
    NA = A.size2 if TransA == 111 else A.size1
    MB = B.size1 if TransB == 111 else B.size2
    NB = B.size2 if TransB == 111 else B.size1
    if (M == MA and N == NB) and NA == MB:
        cblas_dgemm(101, TransA, TransB, M, N, NA, alpha, A.data, A.tda, B.data, B.tda, beta, C.data, C.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zgemm(TransA, TransB, alpha, A, B, beta, C):
    alpha = list(alpha)
    beta = list(beta)
    M = C.size1
    N = C.size2
    MA = A.size1 if TransA == 111 else A.size2
    NA = A.size2 if TransA == 111 else A.size1
    MB = B.size1 if TransB == 111 else B.size2
    NB = B.size2 if TransB == 111 else B.size1
    if (M == MA and N == NB) and NA == MB:
        cblas_zgemm(101, TransA, TransB, M, N, NA, (alpha, 0), A.data, A.tda, B.data, B.tda, (beta, 0), C.data, C.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_dsymm(Side, Uplo, alpha, A, B, beta, C):
    M = C.size1
    N = C.size2
    MA = A.size1
    NA = A.size2
    MB = B.size1
    NB = B.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and ((M == MA and N == NB) and NA == MB) or (Side == 142 and ((M == MB and N == NA) and NB == MA)):
        cblas_dsymm(101, Side, Uplo, M, N, alpha, A.data, A.tda, B.data, B.tda, beta, C.data, C.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zsymm(Side, Uplo, alpha, A, B, beta, C):
    alpha = list(alpha)
    beta = list(beta)
    M = C.size1
    N = C.size2
    MA = A.size1
    NA = A.size2
    MB = B.size1
    NB = B.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and ((M == MA and N == NB) and NA == MB) or (Side == 142 and ((M == MB and N == NA) and NB == MA)):
        cblas_zsymm(101, Side, Uplo, M, N, (alpha, 0), A.data, A.tda, B.data, B.tda, (beta, 0), C.data, C.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_zhemm(Side, Uplo, alpha, A, B, beta, C):
    alpha = list(alpha)
    beta = list(beta)
    M = C.size1
    N = C.size2
    MA = A.size1
    NA = A.size2
    MB = B.size1
    NB = B.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and ((M == MA and N == NB) and NA == MB) or (Side == 142 and ((M == MB and N == NA) and NB == MA)):
        cblas_zhemm(101, Side, Uplo, M, N, (alpha, 0), A.data, A.tda, B.data, B.tda, (beta, 0), C.data, C.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_dsyrk(Uplo, Trans, alpha, A, beta, C):
    M = C.size1
    N = C.size2
    J = A.size1 if Trans == 111 else A.size2
    K = A.size2 if Trans == 111 else A.size1
    if M != N:
        gsl_error('matrix C must be square', 20)
        return 20
    elif N != J:
        gsl_error('invalid length', 19)
        return 19
    cblas_dsyrk(101, Uplo, Trans, N, K, alpha, A.data, A.tda, beta, C.data, C.tda)
    return 0

def gsl_blas_zsyrk(Uplo, Trans, alpha, A, beta, C):
    alpha = list(alpha)
    beta = list(beta)
    M = C.size1
    N = C.size2
    J = A.size1 if Trans == 111 else A.size2
    K = A.size2 if Trans == 111 else A.size1
    if M != N:
        gsl_error('matrix C must be square', 20)
        return 20
    elif N != J:
        gsl_error('invalid length', 19)
        return 19
    cblas_zsyrk(101, Uplo, Trans, N, K, (alpha, 0), A.data, A.tda, (beta, 0), C.data, C.tda)
    return 0

def gsl_blas_zherk(Uplo, Trans, alpha, A, beta, C):
    M = C.size1
    N = C.size2
    J = A.size1 if Trans == 111 else A.size2
    K = A.size2 if Trans == 111 else A.size1
    if M != N:
        gsl_error('matrix C must be square', 20)
        return 20
    elif N != J:
        gsl_error('invalid length', 19)
        return 19
    cblas_zherk(101, Uplo, Trans, N, K, alpha, A.data, A.tda, beta, C.data, C.tda)
    return 0

def gsl_blas_dsyr2k(Uplo, Trans, alpha, A, B, beta, C):
    M = C.size1
    N = C.size2
    MA = A.size1 if Trans == 111 else A.size2
    NA = A.size2 if Trans == 111 else A.size1
    MB = B.size1 if Trans == 111 else B.size2
    NB = B.size2 if Trans == 111 else B.size1
    if M != N:
        gsl_error('matrix C must be square', 20)
        return 20
    elif (N != MA or N != MB) or NA != NB:
        gsl_error('invalid length', 19)
        return 19
    cblas_dsyr2k(101, Uplo, Trans, N, NA, alpha, A.data, A.tda, B.data, B.tda, beta, C.data, C.tda)
    return 0

def gsl_blas_zsyr2k(Uplo, Trans, alpha, A, B, beta, C):
    alpha = list(alpha)
    beta = list(beta)
    M = C.size1
    N = C.size2
    MA = A.size1 if Trans == 111 else A.size2
    NA = A.size2 if Trans == 111 else A.size1
    MB = B.size1 if Trans == 111 else B.size2
    NB = B.size2 if Trans == 111 else B.size1
    if M != N:
        gsl_error('matrix C must be square', 20)
        return 20
    elif (N != MA or N != MB) or NA != NB:
        gsl_error('invalid length', 19)
        return 19
    cblas_zsyr2k(101, Uplo, Trans, N, NA, (alpha, 0), A.data, A.tda, B.data, B.tda, (beta, 0), C.data, C.tda)
    return 0

def gsl_blas_zher2k(Uplo, Trans, alpha, A, B, beta, C):
    alpha = list(alpha)
    M = C.size1
    N = C.size2
    MA = A.size1 if Trans == 111 else A.size2
    NA = A.size2 if Trans == 111 else A.size1
    MB = B.size1 if Trans == 111 else B.size2
    NB = B.size2 if Trans == 111 else B.size1
    if M != N:
        gsl_error('matrix C must be square', 20)
        return 20
    elif (N != MA or N != MB) or NA != NB:
        gsl_error('invalid length', 19)
        return 19
    cblas_zher2k(101, Uplo, Trans, N, NA, (alpha, 0), A.data, A.tda, B.data, B.tda, beta, C.data, C.tda)
    return 0

def gsl_blas_dtrmm(Side, Uplo, TransA, Diag, alpha, A, B):
    M = B.size1
    N = B.size2
    MA = A.size1
    NA = A.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and M == MA or (Side == 142 and N == MA):
        cblas_dtrmm(101, Side, Uplo, TransA, Diag, M, N, alpha, A.data, A.tda, B.data, B.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_ztrmm(Side, Uplo, TransA, Diag, alpha, A, B):
    alpha = list(alpha)
    M = B.size1
    N = B.size2
    MA = A.size1
    NA = A.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and M == MA or (Side == 142 and N == MA):
        cblas_ztrmm(101, Side, Uplo, TransA, Diag, M, N, (alpha, 0), A.data, A.tda, B.data, B.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_dtrsm(Side, Uplo, TransA, Diag, alpha, A, B):
    M = B.size1
    N = B.size2
    MA = A.size1
    NA = A.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and M == MA or (Side == 142 and N == MA):
        cblas_dtrsm(101, Side, Uplo, TransA, Diag, M, N, alpha, A.data, A.tda, B.data, B.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19

def gsl_blas_ztrsm(Side, Uplo, TransA, Diag, alpha, A, B):
    alpha = list(alpha)
    M = B.size1
    N = B.size2
    MA = A.size1
    NA = A.size2
    if MA != NA:
        gsl_error('matrix A must be square', 20)
        return 20
    if Side == 141 and M == MA or (Side == 142 and N == MA):
        cblas_ztrsm(101, Side, Uplo, TransA, Diag, M, N, (alpha, 0), A.data, A.tda, B.data, B.tda)
        return 0
    else:
        gsl_error('invalid length', 19)
        return 19
from ..cblas.dasum import cblas_dasum
from ..cblas.daxpy import cblas_daxpy
from ..cblas.dcopy import cblas_dcopy
from ..cblas.ddot import cblas_ddot
from ..cblas.dgemm import cblas_dgemm
from ..cblas.dgemv import cblas_dgemv
from ..cblas.dger import cblas_dger
from ..cblas.dnrm2 import cblas_dnrm2
from ..cblas.drot import cblas_drot
from ..cblas.drotg import cblas_drotg
from ..cblas.drotm import cblas_drotm
from ..cblas.drotmg import cblas_drotmg
from ..cblas.dscal import cblas_dscal
from ..cblas.dswap import cblas_dswap
from ..cblas.dsymm import cblas_dsymm
from ..cblas.dsymv import cblas_dsymv
from ..cblas.dsyr import cblas_dsyr
from ..cblas.dsyr2 import cblas_dsyr2
from ..cblas.dsyr2k import cblas_dsyr2k
from ..cblas.dsyrk import cblas_dsyrk
from ..cblas.dtrmm import cblas_dtrmm
from ..cblas.dtrmv import cblas_dtrmv
from ..cblas.dtrsm import cblas_dtrsm
from ..cblas.dtrsv import cblas_dtrsv
from ..cblas.dzasum import cblas_dzasum
from ..cblas.dznrm2 import cblas_dznrm2
from ..cblas.idamax import cblas_idamax
from ..cblas.izamax import cblas_izamax
from ..cblas.zaxpy import cblas_zaxpy
from ..cblas.zcopy import cblas_zcopy
from ..cblas.zdotc_sub import cblas_zdotc_sub
from ..cblas.zdotu_sub import cblas_zdotu_sub
from ..cblas.zdscal import cblas_zdscal
from ..cblas.zgemm import cblas_zgemm
from ..cblas.zgemv import cblas_zgemv
from ..cblas.zgerc import cblas_zgerc
from ..cblas.zgeru import cblas_zgeru
from ..cblas.zhemm import cblas_zhemm
from ..cblas.zhemv import cblas_zhemv
from ..cblas.zher import cblas_zher
from ..cblas.zher2 import cblas_zher2
from ..cblas.zher2k import cblas_zher2k
from ..cblas.zherk import cblas_zherk
from ..cblas.zscal import cblas_zscal
from ..cblas.zswap import cblas_zswap
from ..cblas.zsymm import cblas_zsymm
from ..cblas.zsyr2k import cblas_zsyr2k
from ..cblas.zsyrk import cblas_zsyrk
from ..cblas.ztrmm import cblas_ztrmm
from ..cblas.ztrmv import cblas_ztrmv
from ..cblas.ztrsm import cblas_ztrsm
from ..cblas.ztrsv import cblas_ztrsv
from .._err import gsl_error
