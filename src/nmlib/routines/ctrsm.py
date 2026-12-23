from .lsame import lsame
from .xerbla import xerbla

def ctrsm(_SIDE, _UPLO, _TRANSA, _DIAG, _M, _N, _ALPHA, _A, _LDA, _B, _LDB):
    """Solve a complex triangular system of equations with multiple right-hand sides."""
    SIDE = _SIDE[0][_SIDE[1]]
    UPLO = _UPLO[0][_UPLO[1]]
    TRANSA = _TRANSA[0][_TRANSA[1]]
    DIAG = _DIAG[0][_DIAG[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    LDB = _LDB[0][_LDB[1]]
    LSIDE = NOCONJ = NOUNIT = UPPER = False
    I = INFO = J = K = NROWA = 0
    TEMP = complex(0.0, 0.0)
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = LDB
    oB = oB_ - s1B - 1
    LSIDE = lsame(_SIDE, (['L'], 0))
    if LSIDE:
        NROWA = M
    else:
        NROWA = N
    NOCONJ = lsame(_TRANSA, (['T'], 0))
    NOUNIT = lsame(_DIAG, (['N'], 0))
    UPPER = lsame(_UPLO, (['U'], 0))
    INFO = 0
    if not LSIDE and not lsame(_SIDE, (['R'], 0)):
        INFO = 1
    elif not UPPER and not lsame(_UPLO, (['L'], 0)):
        INFO = 2
    elif not lsame(_TRANSA, (['N'], 0)) and not lsame(_TRANSA, (['T'], 0)) and not lsame(_TRANSA, (['C'], 0)):
        INFO = 3
    elif not lsame(_DIAG, (['U'], 0)) and not lsame(_DIAG, (['N'], 0)):
        INFO = 4
    elif M < 0:
        INFO = 5
    elif N < 0:
        INFO = 6
    elif LDA < max(1, NROWA):
        INFO = 9
    elif LDB < max(1, M):
        INFO = 11
    if INFO != 0:
        xerbla((['CTRSM '], 0), ([INFO], 0))
        return
    if N == 0:
        return
    if ALPHA == complex(0.0, 0.0):
        for J in range(1, N + 1):
            for I in range(1, M + 1):
                B_[oB+I+J*s1B] = complex(0.0, 0.0)
        return
    if LSIDE:
        if lsame(_TRANSA, (['N'], 0)):
            if UPPER:
                for J in range(1, N + 1):
                    if ALPHA != complex(1.0, 0.0):
                        for I in range(1, M + 1):
                            B_[oB+I+J*s1B] = ALPHA*B_[oB+I+J*s1B]
                    for K in range(M, 0, -1):
                        if B_[oB+K+J*s1B] != complex(0.0, 0.0):
                            if NOUNIT:
                                B_[oB+K+J*s1B] = B_[oB+K+J*s1B]/A_[oA+K+K*s1A]
                            for I in range(1, K):
                                B_[oB+I+J*s1B] = B_[oB+I+J*s1B] - B_[oB+K+J*s1B]*A_[oA+I+K*s1A]
            else:
                for J in range(1, N + 1):
                    if ALPHA != complex(1.0, 0.0):
                        for I in range(1, M + 1):
                            B_[oB+I+J*s1B] = ALPHA*B_[oB+I+J*s1B]
                    for K in range(1, M + 1):
                        if B_[oB+K+J*s1B] != complex(0.0, 0.0):
                            if NOUNIT:
                                B_[oB+K+J*s1B] = B_[oB+K+J*s1B]/A_[oA+K+K*s1A]
                            for I in range(K + 1, M + 1):
                                B_[oB+I+J*s1B] = B_[oB+I+J*s1B] - B_[oB+K+J*s1B]*A_[oA+I+K*s1A]
        else:
            if UPPER:
                for J in range(1, N + 1):
                    for I in range(1, M + 1):
                        TEMP = ALPHA*B_[oB+I+J*s1B]
                        if NOCONJ:
                            for K in range(1, I):
                                TEMP = TEMP - A_[oA+K+I*s1A]*B_[oB+K+J*s1B]
                            if NOUNIT:
                                TEMP = TEMP/A_[oA+I+I*s1A]
                        else:
                            for K in range(1, I):
                                TEMP = TEMP - A_[oA+K+I*s1A].conjugate()*B_[oB+K+J*s1B]
                            if NOUNIT:
                                TEMP = TEMP/A_[oA+I+I*s1A].conjugate()
                        B_[oB+I+J*s1B] = TEMP
            else:
                for J in range(1, N + 1):
                    for I in range(M, 0, -1):
                        TEMP = ALPHA*B_[oB+I+J*s1B]
                        if NOCONJ:
                            for K in range(I + 1, M + 1):
                                TEMP = TEMP - A_[oA+K+I*s1A]*B_[oB+K+J*s1B]
                            if NOUNIT:
                                TEMP = TEMP/A_[oA+I+I*s1A]
                        else:
                            for K in range(I + 1, M + 1):
                                TEMP = TEMP - A_[oA+K+I*s1A].conjugate()*B_[oB+K+J*s1B]
                            if NOUNIT:
                                TEMP = TEMP/A_[oA+I+I*s1A].conjugate()
                        B_[oB+I+J*s1B] = TEMP
    else:
        if lsame(_TRANSA, (['N'], 0)):
            if UPPER:
                for J in range(1, N + 1):
                    if ALPHA != complex(1.0, 0.0):
                        for I in range(1, M + 1):
                            B_[oB+I+J*s1B] = ALPHA*B_[oB+I+J*s1B]
                    for K in range(1, J):
                        if A_[oA+K+J*s1A] != complex(0.0, 0.0):
                            for I in range(1, M + 1):
                                B_[oB+I+J*s1B] = B_[oB+I+J*s1B] - A_[oA+K+J*s1A]*B_[oB+I+K*s1B]
                    if NOUNIT:
                        TEMP = complex(1.0, 0.0)/A_[oA+J+J*s1A]
                        for I in range(1, M + 1):
                            B_[oB+I+J*s1B] = TEMP*B_[oB+I+J*s1B]
            else:
                for J in range(N, 0, -1):
                    if ALPHA != complex(1.0, 0.0):
                        for I in range(1, M + 1):
                            B_[oB+I+J*s1B] = ALPHA*B_[oB+I+J*s1B]
                    for K in range(J + 1, N + 1):
                        if A_[oA+K+J*s1A] != complex(0.0, 0.0):
                            for I in range(1, M + 1):
                                B_[oB+I+J*s1B] = B_[oB+I+J*s1B] - A_[oA+K+J*s1A]*B_[oB+I+K*s1B]
                    if NOUNIT:
                        TEMP = complex(1.0, 0.0)/A_[oA+J+J*s1A]
                        for I in range(1, M + 1):
                            B_[oB+I+J*s1B] = TEMP*B_[oB+I+J*s1B]
        else:
            if UPPER:
                for K in range(N, 0, -1):
                    if NOUNIT:
                        if NOCONJ:
                            TEMP = complex(1.0, 0.0)/A_[oA+K+K*s1A]
                        else:
                            TEMP = complex(1.0, 0.0)/A_[oA+K+K*s1A].conjugate()
                        for I in range(1, M + 1):
                            B_[oB+I+K*s1B] = TEMP*B_[oB+I+K*s1B]
                    for J in range(1, K):
                        if A_[oA+J+K*s1A] != complex(0.0, 0.0):
                            if NOCONJ:
                                TEMP = A_[oA+J+K*s1A]
                            else:
                                TEMP = A_[oA+J+K*s1A].conjugate()
                            for I in range(1, M + 1):
                                B_[oB+I+J*s1B] = B_[oB+I+J*s1B] - TEMP*B_[oB+I+K*s1B]
                    if ALPHA != complex(1.0, 0.0):
                        for I in range(1, M + 1):
                            B_[oB+I+K*s1B] = ALPHA*B_[oB+I+K*s1B]
            else:
                for K in range(1, N + 1):
                    if NOUNIT:
                        if NOCONJ:
                            TEMP = complex(1.0, 0.0)/A_[oA+K+K*s1A]
                        else:
                            TEMP = complex(1.0, 0.0)/A_[oA+K+K*s1A].conjugate()
                        for I in range(1, M + 1):
                            B_[oB+I+K*s1B] = TEMP*B_[oB+I+K*s1B]
                    for J in range(K + 1, N + 1):
                        if A_[oA+J+K*s1A] != complex(0.0, 0.0):
                            if NOCONJ:
                                TEMP = A_[oA+J+K*s1A]
                            else:
                                TEMP = A_[oA+J+K*s1A].conjugate()
                            for I in range(1, M + 1):
                                B_[oB+I+J*s1B] = B_[oB+I+J*s1B] - TEMP*B_[oB+I+K*s1B]
                    if ALPHA != complex(1.0, 0.0):
                        for I in range(1, M + 1):
                            B_[oB+I+K*s1B] = ALPHA*B_[oB+I+K*s1B]
    return
