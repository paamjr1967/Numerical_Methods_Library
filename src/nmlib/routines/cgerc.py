from .xerbla import xerbla

def cgerc(_M, _N, _ALPHA, _X, _INCX, _Y, _INCY, _A, _LDA):
    """Perform conjugated rank 1 update of a complex general matrix."""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    LDA = _LDA[0][_LDA[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = J = JY = KX = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    INFO = 0
    if M < 0:
        INFO = 1
    elif N < 0:
        INFO = 2
    elif INCX == 0:
        INFO = 5
    elif INCY == 0:
        INFO = 7
    elif LDA < max(1, M):
        INFO = 9
    if INFO != 0:
        xerbla((['CGERC '], 0), ([INFO], 0))
        return
    if M == 0 or N == 0 or ALPHA == complex(0.0, 0.0):
        return
    if INCY > 0:
        JY = 1
    else:
        JY = 1 - (N - 1)*INCY
    if INCX == 1:
        for J in range(1, N + 1):
            if Y_[oY+JY] != complex(0.0, 0.0):
                TEMP = ALPHA*Y_[oY+JY].conjugate()
                for I in range(1, M + 1):
                    A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP
            JY = JY + INCY
    else:
        if INCX > 0:
            KX = 1
        else:
            KX = 1 - (M - 1)*INCX
        for J in range(1, N + 1):
            if Y_[oY+JY] != complex(0.0, 0.0):
                TEMP = ALPHA*Y_[oY+JY].conjugate()
                IX = KX
                for I in range(1, M + 1):
                    A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP
                    IX = IX + INCX
            JY = JY + INCY
    return
