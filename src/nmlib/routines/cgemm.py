from .lsame import lsame
from .xerbla import xerbla

def cgemm(_TRANSA, _TRANSB, _M, _N, _K, _ALPHA, _A, _LDA, _B, _LDB, _BETA, _C, _LDC):
    """Multiply a complex general matrix by a complex general matrix."""
    TRANSA = _TRANSA[0][_TRANSA[1]]
    TRANSB = _TRANSB[0][_TRANSB[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    LDB = _LDB[0][_LDB[1]]
    BETA = _BETA[0][_BETA[1]]
    LDC = _LDC[0][_LDC[1]]
    CONJA = CONJB = NOTA = NOTB = False
    I = INFO = J = L = NROWA = NROWB = 0
    TEMP = complex(0.0, 0.0)
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = LDB
    oB = oB_ - s1B - 1
    C_, oC_ = _C
    s1C = LDC
    oC = oC_ - s1C - 1
    NOTA = lsame(_TRANSA, (['N'], 0))
    NOTB = lsame(_TRANSB, (['N'], 0))
    CONJA = lsame(_TRANSA, (['C'], 0))
    CONJB = lsame(_TRANSB, (['C'], 0))
    if NOTA:
        NROWA = M
        NCOLA = K
    else:
        NROWA = K
        NCOLA = M
    if NOTB:
        NROWB = K
    else:
        NROWB = N
    INFO = 0
    if not NOTA and not CONJA and not lsame(_TRANSA, (['T'], 0)):
        INFO = 1
    elif not NOTB and not CONJB and not lsame(_TRANSB, (['T'], 0)):
        INFO = 2
    elif M < 0:
        INFO = 3
    elif N < 0:
        INFO = 4
    elif K < 0:
        INFO = 5
    elif LDA < max(1, NROWA):
        INFO = 8
    elif LDB < max(1, NROWB):
        INFO = 10
    elif LDC < max(1, M):
        INFO = 13
    if INFO != 0:
        xerbla((['CGEMM '], 0), ([INFO], 0))
        return
    if M == 0 or N == 0 or (ALPHA == complex(0.0, 0.0) or K == 0) and BETA == complex(1.0, 0.0):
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
    if NOTB:
        if NOTA:
            for J in range(1, N + 1):
                if BETA == complex(0.0, 0.0):
                    for I in range(1, M + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
                elif BETA != complex(1.0, 0.0):
                    for I in range(1, M + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                for L in range(1, K + 1):
                    if B_[oB+L+J*s1B] != complex(0.0, 0.0):
                        TEMP = ALPHA*B_[oB+L+J*s1B]
                        for I in range(1, M + 1):
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP*A_[oA+I+L*s1A]
        elif CONJA:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A].conjugate()*B_[oB+L+J*s1B]
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
        else:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A]*B_[oB+L+J*s1B]
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
    elif NOTA:
        if CONJB:
            for J in range(1, N + 1):
                if BETA == complex(0.0, 0.0):
                    for I in range(1, M + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
                elif BETA != complex(1.0, 0.0):
                    for I in range(1, M + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                for L in range(1, K + 1):
                    if B_[oB+J+L*s1B] != complex(0.0, 0.0):
                        TEMP = ALPHA*B_[oB+J+L*s1B].conjugate()
                        for I in range(1, M + 1):
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP*A_[oA+I+L*s1A]
        else:
            for J in range(1, N + 1):
                if BETA == complex(0.0, 0.0):
                    for I in range(1, M + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
                elif BETA != complex(1.0, 0.0):
                    for I in range(1, M + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                for L in range(1, K + 1):
                    if B_[oB+J+L*s1B] != complex(0.0, 0.0):
                        TEMP = ALPHA*B_[oB+J+L*s1B]
                        for I in range(1, M + 1):
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP*A_[oA+I+L*s1A]
    elif CONJA:
        if CONJB:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A].conjugate()*B_[oB+J+L*s1B].conjugate()
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
        else:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A].conjugate()*B_[oB+J+L*s1B]
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
    else:
        if CONJB:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A]*B_[oB+J+L*s1B].conjugate()
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
        else:
            for J in range(1, N + 1):
                for I in range(1, M + 1):
                    TEMP = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A]*B_[oB+J+L*s1B]
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
    return
