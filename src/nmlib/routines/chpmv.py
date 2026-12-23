from .lsame import lsame
from .xerbla import xerbla

def chpmv(_UPLO, _N, _ALPHA, _AP, _X, _INCX, _BETA, _Y, _INCY):
    """Perform the matrix-vector operation."""
    UPLO = _UPLO[0][_UPLO[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    INCX = _INCX[0][_INCX[1]]
    BETA = _BETA[0][_BETA[1]]
    INCY = _INCY[0][_INCY[1]]
    TEMP1 = TEMP2 = complex(0.0, 0.0)
    I = INFO = IX = IY = J = JX = JY = K = KK = KX = KY = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    INFO = 0
    if not lsame(_UPLO, (['U'], 0)) and not lsame(_UPLO, (['L'], 0)):
        INFO = 1
    elif N < 0:
        INFO = 2
    elif INCX == 0:
        INFO = 6
    elif INCY == 0:
        INFO = 9
    if INFO != 0:
        xerbla((['CHPMV '], 0), ([INFO], 0))
        return
    if N == 0 or ALPHA == complex(0.0, 0.0) and BETA == complex(1.0, 0.0):
        return
    if INCX > 0:
        KX = 1
    else:
        KX = 1 - (N - 1)*INCX
    if INCY > 0:
        KY = 1
    else:
        KY = 1 - (N - 1)*INCY
    if BETA != complex(1.0, 0.0):
        if INCY == 1:
            if BETA == complex(0.0, 0.0):
                for I in range(1, N + 1):
                    Y_[oY+I] = complex(0.0, 0.0)
            else:
                for I in range(1, N + 1):
                    Y_[oY+I] = BETA*Y_[oY+I]
        else:
            IY = KY
            if BETA == complex(0.0, 0.0):
                for I in range(1, N + 1):
                    Y_[oY+IY] = complex(0.0, 0.0)
                    IY = IY + INCY
            else:
                for I in range(1, N + 1):
                    Y_[oY+IY] = BETA*Y_[oY+IY]
                    IY = IY + INCY
    if ALPHA == complex(0.0, 0.0):
        return
    KK = 1
    if lsame(_UPLO, (['U'], 0)):
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+J]
                TEMP2 = complex(0.0, 0.0)
                K = KK
                for I in range(1, J):
                    Y_[oY+I] = Y_[oY+I] + TEMP1*AP_[oAP+K]
                    TEMP2 = TEMP2 + AP_[oAP+K].conjugate()*X_[oX+I]
                    K = K + 1
                Y_[oY+J] = Y_[oY+J] + TEMP1*AP_[oAP+KK + J-1].real + ALPHA*TEMP2
                KK = KK + J
        else:
            JX = KX
            JY = KY
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+JX]
                TEMP2 = complex(0.0, 0.0)
                IX = KX
                IY = KY
                _r1 = range(KK, KK + J - 2 + 1)
                for K in _r1:
                    Y_[oY+IY] = Y_[oY+IY] + TEMP1*AP_[oAP+K]
                    TEMP2 = TEMP2 + AP_[oAP+K].conjugate()*X_[oX+IX]
                    IX = IX + INCX
                    IY = IY + INCY
                else: K = _r1.start + len(_r1)*_r1.step
                Y_[oY+JY] = Y_[oY+JY] + TEMP1*AP_[oAP+KK + J-1].real + ALPHA*TEMP2
                JX = JX + INCX
                JY = JY + INCY
                KK = KK + J
    else:
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+J]
                TEMP2 = complex(0.0, 0.0)
                Y_[oY+J] = Y_[oY+J] + TEMP1*AP_[oAP+KK].real
                K = KK + 1
                for I in range(J + 1, N + 1):
                    Y_[oY+I] = Y_[oY+I] + TEMP1*AP_[oAP+K]
                    TEMP2 = TEMP2 + AP_[oAP+K].conjugate()*X_[oX+I]
                    K = K + 1
                Y_[oY+J] = Y_[oY+J] + ALPHA*TEMP2
                KK = KK + (N - J + 1)
        else:
            JX = KX
            JY = KY
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+JX]
                TEMP2 = complex(0.0, 0.0)
                Y_[oY+JY] = Y_[oY+JY] + TEMP1*AP_[oAP+KK].real
                IX = JX
                IY = JY
                _r2 = range(KK + 1, KK + N - J + 1)
                for K in _r2:
                    IX = IX + INCX
                    IY = IY + INCY
                    Y_[oY+IY] = Y_[oY+IY] + TEMP1*AP_[oAP+K]
                    TEMP2 = TEMP2 + AP_[oAP+K].conjugate()*X_[oX+IX]
                else: K = _r2.start + len(_r2)*_r2.step
                Y_[oY+JY] = Y_[oY+JY] + ALPHA*TEMP2
                JX = JX + INCX
                JY = JY + INCY
                KK = KK + (N - J + 1)
    return
