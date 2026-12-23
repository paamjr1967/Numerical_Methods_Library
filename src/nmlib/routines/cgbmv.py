from .lsame import lsame
from .xerbla import xerbla

def cgbmv(_TRANS, _M, _N, _KL, _KU, _ALPHA, _A, _LDA, _X, _INCX, _BETA, _Y, _INCY):
    """Multiply a complex vector by a complex general band matrix."""
    TRANS = _TRANS[0][_TRANS[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    KL = _KL[0][_KL[1]]
    KU = _KU[0][_KU[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    INCX = _INCX[0][_INCX[1]]
    BETA = _BETA[0][_BETA[1]]
    INCY = _INCY[0][_INCY[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = IY = J = JX = JY = K = KUP1 = KX = KY = LENX = 0
    LENY = 0
    NOCONJ = False
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    INFO = 0
    if not lsame(_TRANS, (['N'], 0)) and not lsame(_TRANS, (['T'], 0)) and not lsame(_TRANS, (['C'], 0)):
        INFO = 1
    elif M < 0:
        INFO = 2
    elif N < 0:
        INFO = 3
    elif KL < 0:
        INFO = 4
    elif KU < 0:
        INFO = 5
    elif LDA < KL + KU + 1:
        INFO = 8
    elif INCX == 0:
        INFO = 10
    elif INCY == 0:
        INFO = 13
    if INFO != 0:
        xerbla((['CGBMV '], 0), ([INFO], 0))
        return
    if M == 0 or N == 0 or ALPHA == complex(0.0, 0.0) and BETA == complex(1.0, 0.0):
        return
    NOCONJ = lsame(_TRANS, (['T'], 0))
    if lsame(_TRANS, (['N'], 0)):
        LENX = N
        LENY = M
    else:
        LENX = M
        LENY = N
    if INCX > 0:
        KX = 1
    else:
        KX = 1 - (LENX - 1)*INCX
    if INCY > 0:
        KY = 1
    else:
        KY = 1 - (LENY - 1)*INCY
    if BETA != complex(1.0, 0.0):
        if INCY == 1:
            if BETA == complex(0.0, 0.0):
                for I in range(1, LENY + 1):
                    Y_[oY+I] = complex(0.0, 0.0)
            else:
                for I in range(1, LENY + 1):
                    Y_[oY+I] = BETA*Y_[oY+I]
        else:
            IY = KY
            if BETA == complex(0.0, 0.0):
                for I in range(1, LENY + 1):
                    Y_[oY+IY] = complex(0.0, 0.0)
                    IY = IY + INCY
            else:
                for I in range(1, LENY + 1):
                    Y_[oY+IY] = BETA*Y_[oY+IY]
                    IY = IY + INCY
    if ALPHA == complex(0.0, 0.0):
        return
    KUP1 = KU + 1
    if lsame(_TRANS, (['N'], 0)):
        JX = KX
        if INCY == 1:
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+JX]
                    K = KUP1 - J
                    for I in range(max(1, J - KU), min(M, J + KL) + 1):
                        Y_[oY+I] = Y_[oY+I] + TEMP*A_[oA+K + I+J*s1A]
                JX = JX + INCX
        else:
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+JX]
                    IY = KY
                    K = KUP1 - J
                    for I in range(max(1, J - KU), min(M, J + KL) + 1):
                        Y_[oY+IY] = Y_[oY+IY] + TEMP*A_[oA+K + I+J*s1A]
                        IY = IY + INCY
                JX = JX + INCX
                if J > KU:
                    KY = KY + INCY
    else:
        JY = KY
        if INCX == 1:
            for J in range(1, N + 1):
                TEMP = complex(0.0, 0.0)
                K = KUP1 - J
                if NOCONJ:
                    for I in range(max(1, J - KU), min(M, J + KL) + 1):
                        TEMP = TEMP + A_[oA+K + I+J*s1A]*X_[oX+I]
                else:
                    for I in range(max(1, J - KU), min(M, J + KL) + 1):
                        TEMP = TEMP + A_[oA+K + I+J*s1A].conjugate()*X_[oX+I]
                Y_[oY+JY] = Y_[oY+JY] + ALPHA*TEMP
                JY = JY + INCY
        else:
            for J in range(1, N + 1):
                TEMP = complex(0.0, 0.0)
                IX = KX
                K = KUP1 - J
                if NOCONJ:
                    for I in range(max(1, J - KU), min(M, J + KL) + 1):
                        TEMP = TEMP + A_[oA+K + I+J*s1A]*X_[oX+IX]
                        IX = IX + INCX
                else:
                    for I in range(max(1, J - KU), min(M, J + KL) + 1):
                        TEMP = TEMP + A_[oA+K + I+J*s1A].conjugate()*X_[oX+IX]
                        IX = IX + INCX
                Y_[oY+JY] = Y_[oY+JY] + ALPHA*TEMP
                JY = JY + INCY
                if J > KU:
                    KX = KX + INCX
    return
