from .lsame import lsame
from .xerbla import xerbla

def cherk(_UPLO, _TRANS, _N, _K, _ALPHA, _A, _LDA, _BETA, _C, _LDC):
    """Perform Hermitian rank k update of a complex Hermitian matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    TRANS = _TRANS[0][_TRANS[1]]
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    BETA = _BETA[0][_BETA[1]]
    LDC = _LDC[0][_LDC[1]]
    UPPER = False
    I = INFO = J = L = NROWA = 0
    RTEMP = 0.0
    TEMP = complex(0.0, 0.0)
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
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
    elif not lsame(_TRANS, (['N'], 0)) and not lsame(_TRANS, (['C'], 0)):
        INFO = 2
    elif N < 0:
        INFO = 3
    elif K < 0:
        INFO = 4
    elif LDA < max(1, NROWA):
        INFO = 7
    elif LDC < max(1, N):
        INFO = 10
    if INFO != 0:
        xerbla((['CHERK '], 0), ([INFO], 0))
        return
    if N == 0 or (ALPHA == 0.0 or K == 0) and BETA == 1.0:
        return
    if ALPHA == 0.0:
        if UPPER:
            if BETA == 0.0:
                for J in range(1, N + 1):
                    _r1 = range(1, J + 1)
                    for I in _r1:
                        C_[oC+I+J*s1C] = complex(0.0)
                    else: I = _r1.start + len(_r1)*_r1.step
            else:
                for J in range(1, N + 1):
                    _r2 = range(1, J)
                    for I in _r2:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                    else: I = _r2.start + len(_r2)*_r2.step
                    C_[oC+J+J*s1C] = complex(BETA*C_[oC+J+J*s1C].real)
        else:
            if BETA == 0.0:
                for J in range(1, N + 1):
                    _r3 = range(J, N + 1)
                    for I in _r3:
                        C_[oC+I+J*s1C] = complex(0.0)
                    else: I = _r3.start + len(_r3)*_r3.step
            else:
                for J in range(1, N + 1):
                    C_[oC+J+J*s1C] = complex(BETA*C_[oC+J+J*s1C].real)
                    _r4 = range(J + 1, N + 1)
                    for I in _r4:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                    else: I = _r4.start + len(_r4)*_r4.step
        return
    if lsame(_TRANS, (['N'], 0)):
        if UPPER:
            for J in range(1, N + 1):
                if BETA == 0.0:
                    _r5 = range(1, J + 1)
                    for I in _r5:
                        C_[oC+I+J*s1C] = complex(0.0)
                    else: I = _r5.start + len(_r5)*_r5.step
                elif BETA != 1.0:
                    _r6 = range(1, J)
                    for I in _r6:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                    else: I = _r6.start + len(_r6)*_r6.step
                    C_[oC+J+J*s1C] = complex(BETA*C_[oC+J+J*s1C].real)
                for L in range(1, K + 1):
                    if A_[oA+J+L*s1A] != complex(0.0):
                        TEMP = ALPHA*A_[oA+J+L*s1A].conjugate()
                        _r7 = range(1, J)
                        for I in _r7:
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP*A_[oA+I+L*s1A]
                        else: I = _r7.start + len(_r7)*_r7.step
                        C_[oC+J+J*s1C] = complex(C_[oC+J+J*s1C].real + (TEMP*A_[oA+I+L*s1A]).real)
        else:
            for J in range(1, N + 1):
                if BETA == 0.0:
                    _r8 = range(J, N + 1)
                    for I in _r8:
                        C_[oC+I+J*s1C] = complex(0.0)
                    else: I = _r8.start + len(_r8)*_r8.step
                elif BETA != 1.0:
                    C_[oC+J+J*s1C] = complex(BETA*C_[oC+J+J*s1C].real)
                    _r9 = range(J + 1, N + 1)
                    for I in _r9:
                        C_[oC+I+J*s1C] = BETA*C_[oC+I+J*s1C]
                    else: I = _r9.start + len(_r9)*_r9.step
                for L in range(1, K + 1):
                    if A_[oA+J+L*s1A] != complex(0.0):
                        TEMP = ALPHA*A_[oA+J+L*s1A].conjugate()
                        C_[oC+J+J*s1C] = complex(C_[oC+J+J*s1C].real + (TEMP*A_[oA+J+L*s1A]).real)
                        _r10 = range(J + 1, N + 1)
                        for I in _r10:
                            C_[oC+I+J*s1C] = C_[oC+I+J*s1C] + TEMP*A_[oA+I+L*s1A]
                        else: I = _r10.start + len(_r10)*_r10.step
    else:
        if UPPER:
            for J in range(1, N + 1):
                _r11 = range(1, J)
                for I in _r11:
                    TEMP = complex(0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A].conjugate()*A_[oA+L+J*s1A]
                    if BETA == 0.0:
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
                else: I = _r11.start + len(_r11)*_r11.step
                RTEMP = 0.0
                for L in range(1, K + 1):
                    RTEMP = (RTEMP + A_[oA+L+J*s1A].conjugate()*A_[oA+L+J*s1A]).real
                if BETA == 0.0:
                    C_[oC+J+J*s1C] = complex(ALPHA*RTEMP)
                else:
                    C_[oC+J+J*s1C] = complex(ALPHA*RTEMP + BETA*C_[oC+J+J*s1C].real)
        else:
            for J in range(1, N + 1):
                RTEMP = 0.0
                for L in range(1, K + 1):
                    RTEMP = (RTEMP + A_[oA+L+J*s1A].conjugate()*A_[oA+L+J*s1A]).real
                if BETA == 0.0:
                    C_[oC+J+J*s1C] = complex(ALPHA*RTEMP)
                else:
                    C_[oC+J+J*s1C] = complex(ALPHA*RTEMP + BETA*C_[oC+J+J*s1C].real)
                _r12 = range(J + 1, N + 1)
                for I in _r12:
                    TEMP = complex(0.0)
                    for L in range(1, K + 1):
                        TEMP = TEMP + A_[oA+L+I*s1A].conjugate()*A_[oA+L+J*s1A]
                    if BETA == 0.0:
                        C_[oC+I+J*s1C] = ALPHA*TEMP
                    else:
                        C_[oC+I+J*s1C] = ALPHA*TEMP + BETA*C_[oC+I+J*s1C]
                else: I = _r12.start + len(_r12)*_r12.step
    return
