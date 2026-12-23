from .lsame import lsame
from .xerbla import xerbla

def csyr2k(_UPLO, _TRANS, _N, _K, _ALPHA, _A, _LDA, _B, _LDB, _BETA, _C, _LDC):
    """Perform symmetric rank 2k update of a complex symmetric matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    TRANS = _TRANS[0][_TRANS[1]]
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    LDB = _LDB[0][_LDB[1]]
    BETA = _BETA[0][_BETA[1]]
    LDC = _LDC[0][_LDC[1]]
    UPPER = False
    I = INFO = J = L = NROWA = 0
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
    if lsame(_TRANS, (['N'], 0)):
        NROWA = N
    else:
        NROWA = K
    UPPER = lsame(_UPLO, (['U'], 0))
    INFO = 0
    if not UPPER and not lsame(_UPLO, (['L'], 0)):
        INFO = 1
    elif not lsame(_TRANS, (['N'], 0)) and not lsame(_TRANS, (['T'], 0)):
        INFO = 2
    elif N < 0:
        INFO = 3
    elif K < 0:
        INFO = 4
    elif LDA < max(1, NROWA):
        INFO = 7
    elif LDB < max(1, NROWA):
        INFO = 9
    elif LDC < max(1, N):
        INFO = 12
    if INFO != 0:
        xerbla((['CSYR2K'], 0), ([INFO], 0))
        return
    if N == 0 or (ALPHA == complex(0.0, 0.0) or K == 0) and BETA == complex(1.0, 0.0):
        return
    if ALPHA == complex(0.0, 0.0):
        if UPPER:
            if BETA == complex(0.0, 0.0):
                for J in range(1, N + 1):
                    for I in range(1, J + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
            else:
                for J in range(1, N + 1):
                    for I in range(1, J + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
        else:
            if BETA == complex(0.0, 0.0):
                for J in range(1, N + 1):
                    for I in range(J, N + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
            else:
                for J in range(1, N + 1):
                    for I in range(J, N + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
        return
    if lsame(_TRANS, (['N'], 0)):
        if UPPER:
            for J in range(1, N + 1):
                if BETA == complex(0.0, 0.0):
                    for I in range(1, J + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
                elif BETA != complex(1.0, 0.0):
                    for I in range(1, J + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                for L in range(1, K + 1):
                    if A_[oA+J+L*s1A] != complex(0.0, 0.0) or B_[oB+J+L*s1B] != complex(0.0, 0.0):
                        TEMP1 = ALPHA*B_[oB+J+L*s1B]
                        TEMP2 = ALPHA*A_[oA+J+L*s1A]
                        for I in range(1, J + 1):
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + A_[oA+I+L*s1A]*TEMP1 + B_[oB+I+L*s1B]*TEMP2
        else:
            for J in range(1, N + 1):
                if BETA == complex(0.0, 0.0):
                    for I in range(J, N + 1):
                        C_[oC+I+J*s1C] = complex(0.0, 0.0)
                elif BETA != complex(1.0, 0.0):
                    for I in range(J, N + 1):
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                for L in range(1, K + 1):
                    if A_[oA+J+L*s1A] != complex(0.0, 0.0) or B_[oB+J+L*s1B] != complex(0.0, 0.0):
                        TEMP1 = ALPHA*B_[oB+J+L*s1B]
                        TEMP2 = ALPHA*A_[oA+J+L*s1A]
                        for I in range(J, N + 1):
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + A_[oA+I+L*s1A]*TEMP1 + B_[oB+I+L*s1B]*TEMP2
    else:
        if UPPER:
            for J in range(1, N + 1):
                for I in range(1, J + 1):
                    TEMP1 = complex(0.0, 0.0)
                    TEMP2 = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP1 = TEMP1 + A_[oA+L+I*s1A]*B_[oB+L+J*s1B]
                        TEMP2 = TEMP2 + B_[oB+L+I*s1B]*A_[oA+L+J*s1A]
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP1 + ALPHA*TEMP2
                    else:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C] + ALPHA*TEMP1 + ALPHA*TEMP2
        else:
            for J in range(1, N + 1):
                for I in range(J, N + 1):
                    TEMP1 = complex(0.0, 0.0)
                    TEMP2 = complex(0.0, 0.0)
                    for L in range(1, K + 1):
                        TEMP1 = TEMP1 + A_[oA+L+I*s1A]*B_[oB+L+J*s1B]
                        TEMP2 = TEMP2 + B_[oB+L+I*s1B]*A_[oA+L+J*s1A]
                    if BETA == complex(0.0, 0.0):
                        C_[oC+I+J*s1C] = ALPHA*TEMP1 + ALPHA*TEMP2
                    else:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C] + ALPHA*TEMP1 + ALPHA*TEMP2
    return
