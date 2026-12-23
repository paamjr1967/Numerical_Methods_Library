from .lsame import lsame
from .xerbla import xerbla

def ssyr2(_UPLO, _N, _ALPHA, _X, _INCX, _Y, _INCY, _A, _LDA):
    """Perform symmetric rank 2 update of a real symmetric matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    LDA = _LDA[0][_LDA[1]]
    TEMP1 = TEMP2 = 0.0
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
        xerbla((['SSYR2 '], 0), ([INFO], 0))
        return
    if N == 0 or ALPHA == 0.0:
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
                if X_[oX+J] != 0.0 or Y_[oY+J] != 0.0:
                    TEMP1 = ALPHA*Y_[oY+J]
                    TEMP2 = ALPHA*X_[oX+J]
                    for I in range(1, J + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP1 + Y_[oY+I]*TEMP2
        else:
            for J in range(1, N + 1):
                if X_[oX+JX] != 0.0 or Y_[oY+JY] != 0.0:
                    TEMP1 = ALPHA*Y_[oY+JY]
                    TEMP2 = ALPHA*X_[oX+JX]
                    IX = KX
                    IY = KY
                    for I in range(1, J + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP1 + Y_[oY+IY]*TEMP2
                        IX = IX + INCX
                        IY = IY + INCY
                JX = JX + INCX
                JY = JY + INCY
    else:
        if INCX == 1 and INCY == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != 0.0 or Y_[oY+J] != 0.0:
                    TEMP1 = ALPHA*Y_[oY+J]
                    TEMP2 = ALPHA*X_[oX+J]
                    for I in range(J, N + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP1 + Y_[oY+I]*TEMP2
        else:
            for J in range(1, N + 1):
                if X_[oX+JX] != 0.0 or Y_[oY+JY] != 0.0:
                    TEMP1 = ALPHA*Y_[oY+JY]
                    TEMP2 = ALPHA*X_[oX+JX]
                    IX = JX
                    IY = JY
                    for I in range(J, N + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP1 + Y_[oY+IY]*TEMP2
                        IX = IX + INCX
                        IY = IY + INCY
                JX = JX + INCX
                JY = JY + INCY
    return
