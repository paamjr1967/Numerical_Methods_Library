from .lsame import lsame
from .xerbla import xerbla

def cher2(_UPLO, _N, _ALPHA, _X, _INCX, _Y, _INCY, _A, _LDA):
    """Perform Hermitian rank 2 update of a complex Hermitian matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    LDA = _LDA[0][_LDA[1]]
    TEMP1 = TEMP2 = complex(0.0, 0.0)
    I = INFO = IX = IY = J = JX = JY = KX = KY = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    INFO = 0
    if not lsame(_UPLO, (['U'], 0)) and not lsame(_UPLO, (['L'], 0)):
        INFO = 1
    elif N < 0:
        INFO = 2
    elif INCX == 0:
        INFO = 5
    elif INCY == 0:
        INFO = 7
    elif LDA < max(1, N):
        INFO = 9
    if INFO != 0:
        xerbla((['CHER2 '], 0), ([INFO], 0))
        return
    if N == 0 or ALPHA == complex(0.0, 0.0):
        return
    if INCX != 1 or INCY != 1:
        if INCX > 0:
            KX = 1
        else:
            KX = 1 - (N - 1)*INCX
        if INCY > 0:
            KY = 1
        else:
            KY = 1 - (N - 1)*INCY
        JX = KX
        JY = KY
    if lsame(_UPLO, (['U'], 0)):
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != complex(0.0, 0.0) or Y_[oY+J] != complex(0.0, 0.0):
                    TEMP1 = ALPHA*Y_[oY+J].conjugate()
                    TEMP2 = (ALPHA*X_[oX+J]).conjugate()
                    for I in range(1, J):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP1 + Y_[oY+I]*TEMP2
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (X_[oX+J]*TEMP1 + Y_[oY+J]*TEMP2).real)
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
        else:
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0) or Y_[oY+JY] != complex(0.0, 0.0):
                    TEMP1 = ALPHA*Y_[oY+JY].conjugate()
                    TEMP2 = (ALPHA*X_[oX+JX]).conjugate()
                    IX = KX
                    IY = KY
                    for I in range(1, J):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP1 + Y_[oY+IY]*TEMP2
                        IX = IX + INCX
                        IY = IY + INCY
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (X_[oX+JX]*TEMP1 + Y_[oY+JY]*TEMP2).real)
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
                JX = JX + INCX
                JY = JY + INCY
    else:
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != complex(0.0, 0.0) or Y_[oY+J] != complex(0.0, 0.0):
                    TEMP1 = ALPHA*Y_[oY+J].conjugate()
                    TEMP2 = (ALPHA*X_[oX+J]).conjugate()
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (X_[oX+J]*TEMP1 + Y_[oY+J]*TEMP2).real)
                    for I in range(J + 1, N + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP1 + Y_[oY+I]*TEMP2
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
        else:
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0) or Y_[oY+JY] != complex(0.0, 0.0):
                    TEMP1 = ALPHA*Y_[oY+JY].conjugate()
                    TEMP2 = (ALPHA*X_[oX+JX]).conjugate()
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (X_[oX+JX]*TEMP1 + Y_[oY+JY]*TEMP2).real)
                    IX = JX
                    IY = JY
                    for I in range(J + 1, N + 1):
                        IX = IX + INCX
                        IY = IY + INCY
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP1 + Y_[oY+IY]*TEMP2
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
                JX = JX + INCX
                JY = JY + INCY
    return
