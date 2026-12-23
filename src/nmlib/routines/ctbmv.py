from .lsame import lsame
from .xerbla import xerbla

def ctbmv(_UPLO, _TRANS, _DIAG, _N, _K, _A, _LDA, _X, _INCX):
    """Multiply a complex vector by a complex triangular band matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    TRANS = _TRANS[0][_TRANS[1]]
    DIAG = _DIAG[0][_DIAG[1]]
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    LDA = _LDA[0][_LDA[1]]
    INCX = _INCX[0][_INCX[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = J = JX = KPLUS1 = KX = L = 0
    NOCONJ = NOUNIT = False
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    INFO = 0
    if not lsame(_UPLO, (['U'], 0)) and not lsame(_UPLO, (['L'], 0)):
        INFO = 1
    elif not lsame(_TRANS, (['N'], 0)) and not lsame(_TRANS, (['T'], 0)) and not lsame(_TRANS, (['C'], 0)):
        INFO = 2
    elif not lsame(_DIAG, (['U'], 0)) and not lsame(_DIAG, (['N'], 0)):
        INFO = 3
    elif N < 0:
        INFO = 4
    elif K < 0:
        INFO = 5
    elif LDA < K + 1:
        INFO = 7
    elif INCX == 0:
        INFO = 9
    if INFO != 0:
        xerbla((['CTBMV '], 0), ([INFO], 0))
        return
    if N == 0:
        return
    NOCONJ = lsame(_TRANS, (['T'], 0))
    NOUNIT = lsame(_DIAG, (['N'], 0))
    if INCX <= 0:
        KX = 1 - (N - 1)*INCX
    elif INCX != 1:
        KX = 1
    if lsame(_TRANS, (['N'], 0)):
        if lsame(_UPLO, (['U'], 0)):
            KPLUS1 = K + 1
            if INCX == 1:
                for J in range(1, N + 1):
                    if X_[oX+J] != complex(0.0, 0.0):
                        TEMP = X_[oX+J]
                        L = KPLUS1 - J
                        for I in range(max(1, J - K), J):
                            X_[oX+I] = X_[oX+I] + TEMP*A_[oA+L + I+J*s1A]
                        if NOUNIT:
                            X_[oX+J] = X_[oX+J]*A_[oA+KPLUS1+J*s1A]
            else:
                JX = KX
                for J in range(1, N + 1):
                    if X_[oX+JX] != complex(0.0, 0.0):
                        TEMP = X_[oX+JX]
                        IX = KX
                        L = KPLUS1 - J
                        for I in range(max(1, J - K), J):
                            X_[oX+IX] = X_[oX+IX] + TEMP*A_[oA+L + I+J*s1A]
                            IX = IX + INCX
                        if NOUNIT:
                            X_[oX+JX] = X_[oX+JX]*A_[oA+KPLUS1+J*s1A]
                    JX = JX + INCX
                    if J > K:
                        KX = KX + INCX
        else:
            if INCX == 1:
                for J in range(N, 0, -1):
                    if X_[oX+J] != complex(0.0, 0.0):
                        TEMP = X_[oX+J]
                        L = 1 - J
                        for I in range(min(N, J + K), J, -1):
                            X_[oX+I] = X_[oX+I] + TEMP*A_[oA+L + I+J*s1A]
                        if NOUNIT:
                            X_[oX+J] = X_[oX+J]*A_[oA+J*s1A+1]
            else:
                KX = KX + (N - 1)*INCX
                JX = KX
                for J in range(N, 0, -1):
                    if X_[oX+JX] != complex(0.0, 0.0):
                        TEMP = X_[oX+JX]
                        IX = KX
                        L = 1 - J
                        for I in range(min(N, J + K), J, -1):
                            X_[oX+IX] = X_[oX+IX] + TEMP*A_[oA+L + I+J*s1A]
                            IX = IX - INCX
                        if NOUNIT:
                            X_[oX+JX] = X_[oX+JX]*A_[oA+J*s1A+1]
                    JX = JX - INCX
                    if N - J >= K:
                        KX = KX - INCX
    else:
        if lsame(_UPLO, (['U'], 0)):
            KPLUS1 = K + 1
            if INCX == 1:
                for J in range(N, 0, -1):
                    TEMP = X_[oX+J]
                    L = KPLUS1 - J
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+KPLUS1+J*s1A]
                        for I in range(J - 1, max(1, J - K) - 1, -1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A]*X_[oX+I]
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+KPLUS1+J*s1A].conjugate()
                        for I in range(J - 1, max(1, J - K) - 1, -1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A].conjugate()*X_[oX+I]
                    X_[oX+J] = TEMP
            else:
                KX = KX + (N - 1)*INCX
                JX = KX
                for J in range(N, 0, -1):
                    TEMP = X_[oX+JX]
                    KX = KX - INCX
                    IX = KX
                    L = KPLUS1 - J
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+KPLUS1+J*s1A]
                        for I in range(J - 1, max(1, J - K) - 1, -1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A]*X_[oX+IX]
                            IX = IX - INCX
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+KPLUS1+J*s1A].conjugate()
                        for I in range(J - 1, max(1, J - K) - 1, -1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A].conjugate()*X_[oX+IX]
                            IX = IX - INCX
                    X_[oX+JX] = TEMP
                    JX = JX - INCX
        else:
            if INCX == 1:
                for J in range(1, N + 1):
                    TEMP = X_[oX+J]
                    L = 1 - J
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J*s1A+1]
                        for I in range(J + 1, min(N, J + K) + 1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A]*X_[oX+I]
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J*s1A+1].conjugate()
                        for I in range(J + 1, min(N, J + K) + 1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A].conjugate()*X_[oX+I]
                    X_[oX+J] = TEMP
            else:
                JX = KX
                for J in range(1, N + 1):
                    TEMP = X_[oX+JX]
                    KX = KX + INCX
                    IX = KX
                    L = 1 - J
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J*s1A+1]
                        for I in range(J + 1, min(N, J + K) + 1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A]*X_[oX+IX]
                            IX = IX + INCX
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J*s1A+1].conjugate()
                        for I in range(J + 1, min(N, J + K) + 1):
                            TEMP = TEMP + A_[oA+L + I+J*s1A].conjugate()*X_[oX+IX]
                            IX = IX + INCX
                    X_[oX+JX] = TEMP
                    JX = JX + INCX
    return
