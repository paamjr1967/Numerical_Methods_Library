from .lsame import lsame
from .xerbla import xerbla

def chemm(_SIDE, _UPLO, _M, _N, _ALPHA, _A, _LDA, _B, _LDB, _BETA, _C, _LDC):
    """Multiply a complex general matrix by a complex Hermitian matrix."""
    SIDE = _SIDE[0][_SIDE[1]]
    UPLO = _UPLO[0][_UPLO[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    LDB = _LDB[0][_LDB[1]]
    BETA = _BETA[0][_BETA[1]]
    LDC = _LDC[0][_LDC[1]]
    UPPER = False
    I = INFO = J = K = NROWA = 0
    TEMP1 = TEMP2 = complex(0.0, 0.0)
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = LDB
    oB = oB_ - s1B - 1
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    if lsame(_SIDE, (['L'], 0)):
        NROWA = M
    else:
        NROWA = N
    UPPER = lsame(_UPLO, (['U'], 0))
    INFO = 0
    if not lsame(_SIDE, (['L'], 0)) and not lsame(_SIDE, (['R'], 0)):
        INFO = 1
    elif not UPPER and not lsame(_UPLO, (['L'], 0)):
        INFO = 2
    elif M < 0:
        INFO = 3
    elif N < 0:
        INFO = 4
    elif LDA < max(1, NROWA):
        INFO = 7
    elif LDB < max(1, M):
        INFO = 9
    elif LDC < max(1, M):
        INFO = 12
    if INFO != 0:
        xerbla((['CHEMM '], 0), ([INFO], 0))
        return
    if M == 0 or N == 0 or ALPHA == complex(0.0, 0.0) and BETA == complex(1.0, 0.0):
        return
    if ALPHA == complex(0.0, 0.0):
        if BETA == complex(0.0, 0.0):
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    C_[oC+I+J*s1C] = complex(0.0, 0.0)
        else:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
        return
    if lsame(_SIDE, (['L'], 0)):
        if UPPER:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP1 = ALPHA*B_[oB+I+J*s1B]
                    TEMP2 = complex(0.0, 0.0)
                    for K in range(1, I):
                        C_[oC+K+J*s1C] = C_[oC+K+J*s1C] + TEMP1*A_[oA+K+I*s1A]
                        TEMP2 = TEMP2 + B_[oB+K+J*s1B]*A_[oA+K+I*s1A].conjugate()
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = TEMP1*A_[oA+I+I*s1A].real + ALPHA*TEMP2
                    else:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C] + TEMP1*A_[oA+I+I*s1A].real + ALPHA*TEMP2
        else:
            for J in range(1, N + 1):
                for I in range(M, 0, -1):
                    TEMP1 = ALPHA*B_[oB+I+J*s1B]
                    TEMP2 = complex(0.0, 0.0)
                    for K in range(I + 1, M + 1):
                        C_[oC+K+J*s1C] = C_[oC+K+J*s1C] + TEMP1*A_[oA+K+I*s1A]
                        TEMP2 = TEMP2 + B_[oB+K+J*s1B]*A_[oA+K+I*s1A].conjugate()
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = TEMP1*A_[oA+I+I*s1A].real + ALPHA*TEMP2
                    else:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C] + TEMP1*A_[oA+I+I*s1A].real + ALPHA*TEMP2
    else:
        for J in range(1, N + 1):
            TEMP1 = ALPHA*A_[oA+J+J*s1A].real
            if BETA == complex(0.0, 0.0):
                for I in range(1, M + 1):
                    C_[oC+I+J*s1C] = TEMP1*B_[oB+I+J*s1B]
            else:
                for I in range(1, M + 1):
                    C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C] + TEMP1*B_[oB+I+J*s1B]
            for K in range(1, J):
                if UPPER:
                    TEMP1 = ALPHA*A_[oA+K+J*s1A]
                else:
                    TEMP1 = ALPHA*A_[oA+J+K*s1A].conjugate()
                for I in range(1, M + 1):
                    C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP1*B_[oB+I+K*s1B]
            for K in range(J + 1, N + 1):
                if UPPER:
                    TEMP1 = ALPHA*A_[oA+J+K*s1A].conjugate()
                else:
                    TEMP1 = ALPHA*A_[oA+K+J*s1A]
                for I in range(1, M + 1):
                    C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP1*B_[oB+I+K*s1B]
    return
