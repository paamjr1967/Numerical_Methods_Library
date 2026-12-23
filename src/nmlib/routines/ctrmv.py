from .lsame import lsame
from .xerbla import xerbla

def ctrmv(_UPLO, _TRANS, _DIAG, _N, _A, _LDA, _X, _INCX):
    """Multiply a complex vector by a complex triangular matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    TRANS = _TRANS[0][_TRANS[1]]
    DIAG = _DIAG[0][_DIAG[1]]
    N = _N[0][_N[1]]
    LDA = _LDA[0][_LDA[1]]
    INCX = _INCX[0][_INCX[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = J = JX = KX = 0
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
    elif LDA < max(1, N):
        INFO = 6
    elif INCX == 0:
        INFO = 8
    if INFO != 0:
        xerbla((['CTRMV '], 0), ([INFO], 0))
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
            if INCX == 1:
                for J in range(1, N + 1):
                    if X_[oX+J] != complex(0.0, 0.0):
                        TEMP = X_[oX+J]
                        for I in range(1, J):
                            X_[oX+I] = X_[oX+I] + TEMP*A_[oA+I+J*s1A]
                        if NOUNIT:
                            X_[oX+J] = X_[oX+J]*A_[oA+J+J*s1A]
            else:
                JX = KX
                for J in range(1, N + 1):
                    if X_[oX+JX] != complex(0.0, 0.0):
                        TEMP = X_[oX+JX]
                        IX = KX
                        for I in range(1, J):
                            X_[oX+IX] = X_[oX+IX] + TEMP*A_[oA+I+J*s1A]
                            IX = IX + INCX
                        if NOUNIT:
                            X_[oX+JX] = X_[oX+JX]*A_[oA+J+J*s1A]
                    JX = JX + INCX
        else:
            if INCX == 1:
                for J in range(N, 0, -1):
                    if X_[oX+J] != complex(0.0, 0.0):
                        TEMP = X_[oX+J]
                        for I in range(N, J, -1):
                            X_[oX+I] = X_[oX+I] + TEMP*A_[oA+I+J*s1A]
                        if NOUNIT:
                            X_[oX+J] = X_[oX+J]*A_[oA+J+J*s1A]
            else:
                KX = KX + (N - 1)*INCX
                JX = KX
                for J in range(N, 0, -1):
                    if X_[oX+JX] != complex(0.0, 0.0):
                        TEMP = X_[oX+JX]
                        IX = KX
                        for I in range(N, J, -1):
                            X_[oX+IX] = X_[oX+IX] + TEMP*A_[oA+I+J*s1A]
                            IX = IX - INCX
                        if NOUNIT:
                            X_[oX+JX] = X_[oX+JX]*A_[oA+J+J*s1A]
                    JX = JX - INCX
    else:
        if lsame(_UPLO, (['U'], 0)):
            if INCX == 1:
                for J in range(N, 0, -1):
                    TEMP = X_[oX+J]
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A]
                        for I in range(J - 1, 0, -1):
                            TEMP = TEMP + A_[oA+I+J*s1A]*X_[oX+I]
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A].conjugate()
                        for I in range(J - 1, 0, -1):
                            TEMP = TEMP + A_[oA+I+J*s1A].conjugate()*X_[oX+I]
                    X_[oX+J] = TEMP
            else:
                JX = KX + (N - 1)*INCX
                for J in range(N, 0, -1):
                    TEMP = X_[oX+JX]
                    IX = JX
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A]
                        for I in range(J - 1, 0, -1):
                            IX = IX - INCX
                            TEMP = TEMP + A_[oA+I+J*s1A]*X_[oX+IX]
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A].conjugate()
                        for I in range(J - 1, 0, -1):
                            IX = IX - INCX
                            TEMP = TEMP + A_[oA+I+J*s1A].conjugate()*X_[oX+IX]
                    X_[oX+JX] = TEMP
                    JX = JX - INCX
        else:
            if INCX == 1:
                for J in range(1, N + 1):
                    TEMP = X_[oX+J]
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A]
                        for I in range(J + 1, N + 1):
                            TEMP = TEMP + A_[oA+I+J*s1A]*X_[oX+I]
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A].conjugate()
                        for I in range(J + 1, N + 1):
                            TEMP = TEMP + A_[oA+I+J*s1A].conjugate()*X_[oX+I]
                    X_[oX+J] = TEMP
            else:
                JX = KX
                for J in range(1, N + 1):
                    TEMP = X_[oX+JX]
                    IX = JX
                    if NOCONJ:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A]
                        for I in range(J + 1, N + 1):
                            IX = IX + INCX
                            TEMP = TEMP + A_[oA+I+J*s1A]*X_[oX+IX]
                    else:
                        if NOUNIT:
                            TEMP = TEMP*A_[oA+J+J*s1A].conjugate()
                        for I in range(J + 1, N + 1):
                            IX = IX + INCX
                            TEMP = TEMP + A_[oA+I+J*s1A].conjugate()*X_[oX+IX]
                    X_[oX+JX] = TEMP
                    JX = JX + INCX
    return
