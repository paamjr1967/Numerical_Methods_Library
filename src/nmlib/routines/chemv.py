from .lsame import lsame
from .xerbla import xerbla

def chemv(_UPLO, _N, _ALPHA, _A, _LDA, _X, _INCX, _BETA, _Y, _INCY):
    """Multiply a complex vector by a complex Hermitian matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    LDA = _LDA[0][_LDA[1]]
    INCX = _INCX[0][_INCX[1]]
    BETA = _BETA[0][_BETA[1]]
    INCY = _INCY[0][_INCY[1]]
    TEMP1 = TEMP2 = complex(0.0, 0.0)
    I = INFO = IX = IY = J = JX = JY = KX = KY = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    INFO = 0
    if not lsame(_UPLO, (['U'], 0)) and not lsame(_UPLO, (['L'], 0)):
        INFO = 1
    elif N < 0:
        INFO = 2
    elif LDA < max(1, N):
        INFO = 5
    elif INCX == 0:
        INFO = 7
    elif INCY == 0:
        INFO = 10
    if INFO != 0:
        xerbla((['CHEMV '], 0), ([INFO], 0))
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
    if lsame(_UPLO, (['U'], 0)):
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+J]
                TEMP2 = complex(0.0, 0.0)
                for I in range(1, J):
                    Y_[oY+I] = Y_[oY+I] + TEMP1*A_[oA+I+J*s1A]
                    TEMP2 = TEMP2 + A_[oA+I+J*s1A].conjugate()*X_[oX+I]
                Y_[oY+J] = Y_[oY+J] + TEMP1*A_[oA+J+J*s1A].real + ALPHA*TEMP2
        else:
            JX = KX
            JY = KY
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+JX]
                TEMP2 = complex(0.0, 0.0)
                IX = KX
                IY = KY
                for I in range(1, J):
                    Y_[oY+IY] = Y_[oY+IY] + TEMP1*A_[oA+I+J*s1A]
                    TEMP2 = TEMP2 + A_[oA+I+J*s1A].conjugate()*X_[oX+IX]
                    IX = IX + INCX
                    IY = IY + INCY
                Y_[oY+JY] = Y_[oY+JY] + TEMP1*A_[oA+J+J*s1A].real + ALPHA*TEMP2
                JX = JX + INCX
                JY = JY + INCY
    else:
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+J]
                TEMP2 = complex(0.0, 0.0)
                Y_[oY+J] = Y_[oY+J] + TEMP1*A_[oA+J+J*s1A].real
                for I in range(J + 1, N + 1):
                    Y_[oY+I] = Y_[oY+I] + TEMP1*A_[oA+I+J*s1A]
                    TEMP2 = TEMP2 + A_[oA+I+J*s1A].conjugate()*X_[oX+I]
                Y_[oY+J] = Y_[oY+J] + ALPHA*TEMP2
        else:
            JX = KX
            JY = KY
            for J in range(1, N + 1):
                TEMP1 = ALPHA*X_[oX+JX]
                TEMP2 = complex(0.0, 0.0)
                Y_[oY+JY] = Y_[oY+JY] + TEMP1*A_[oA+J+J*s1A].real
                IX = JX
                IY = JY
                for I in range(J + 1, N + 1):
                    IX = IX + INCX
                    IY = IY + INCY
                    Y_[oY+IY] = Y_[oY+IY] + TEMP1*A_[oA+I+J*s1A]
                    TEMP2 = TEMP2 + A_[oA+I+J*s1A].conjugate()*X_[oX+IX]
                Y_[oY+JY] = Y_[oY+JY] + ALPHA*TEMP2
                JX = JX + INCX
                JY = JY + INCY
    return
