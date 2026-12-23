from .lsame import lsame
from .xerbla import xerbla

def cgemv(_TRANS, _M, _N, _ALPHA, _A, _LDA, _X, _INCX, _BETA, _Y, _INCY):
    """Multiply a complex vector by a complex general matrix."""
    TRANS = _TRANS[0][_TRANS[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    INCX = _INCX[0][_INCX[1]]
    BETA = _BETA[0][_BETA[1]]
    INCY = _INCY[0][_INCY[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = IY = J = JX = JY = KX = KY = LENX = LENY = 0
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
    elif LDA < max(1, M):
        INFO = 6
    elif INCX == 0:
        INFO = 8
    elif INCY == 0:
        INFO = 11
    if INFO != 0:
        xerbla((['CGEMV '], 0), ([INFO], 0))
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
    if lsame(_TRANS, (['N'], 0)):
        JX = KX
        if INCY == 1:
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+JX]
                    for I in range(1, M + 1):
                        Y_[oY+I] = Y_[oY+I] + TEMP*A_[oA+I+J*s1A]
                JX = JX + INCX
        else:
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+JX]
                    IY = KY
                    for I in range(1, M + 1):
                        Y_[oY+IY] = Y_[oY+IY] + TEMP*A_[oA+I+J*s1A]
                        IY = IY + INCY
                JX = JX + INCX
    else:
        JY = KY
        if INCX == 1:
            for J in range(1, N + 1):
                TEMP = complex(0.0, 0.0)
                if NOCONJ:
                    for I in range(1, M + 1):
                        TEMP = TEMP + A_[oA+I+J*s1A]*X_[oX+I]
                else:
                    for I in range(1, M + 1):
                        TEMP = TEMP + A_[oA+I+J*s1A].conjugate()*X_[oX+I]
                Y_[oY+JY] = Y_[oY+JY] + ALPHA*TEMP
                JY = JY + INCY
        else:
            for J in range(1, N + 1):
                TEMP = complex(0.0, 0.0)
                IX = KX
                if NOCONJ:
                    for I in range(1, M + 1):
                        TEMP = TEMP + A_[oA+I+J*s1A]*X_[oX+IX]
                        IX = IX + INCX
                else:
                    for I in range(1, M + 1):
                        TEMP = TEMP + A_[oA+I+J*s1A].conjugate()*X_[oX+IX]
                        IX = IX + INCX
                Y_[oY+JY] = Y_[oY+JY] + ALPHA*TEMP
                JY = JY + INCY
    return
