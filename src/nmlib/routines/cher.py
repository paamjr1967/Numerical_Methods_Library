from .lsame import lsame
from .xerbla import xerbla

def cher(_UPLO, _N, _ALPHA, _X, _INCX, _A, _LDA):
    """Perform Hermitian rank 1 update of a complex Hermitian matrix."""
    UPLO = _UPLO[0][_UPLO[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    INCX = _INCX[0][_INCX[1]]
    LDA = _LDA[0][_LDA[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = J = JX = KX = 0
    X_, oX_ = _X
    oX = oX_ - 1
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
    elif LDA < max(1, N):
        INFO = 7
    if INFO != 0:
        xerbla((['CHER  '], 0), ([INFO], 0))
        return
    if N == 0 or ALPHA == complex(0.0, 0.0).real:
        return
    if INCX <= 0:
        KX = 1 - (N - 1)*INCX
    elif INCX != 1:
        KX = 1
    if lsame(_UPLO, (['U'], 0)):
        if INCX == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+J].conjugate()
                    for I in range(1, J):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (X_[oX+J]*TEMP).real)
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
        else:
            JX = KX
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+JX].conjugate()
                    IX = KX
                    for I in range(1, J):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP
                        IX = IX + INCX
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (X_[oX+JX]*TEMP).real)
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
                JX = JX + INCX
    else:
        if INCX == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+J].conjugate()
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (TEMP*X_[oX+J]).real)
                    for I in range(J + 1, N + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+I]*TEMP
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
        else:
            JX = KX
            for J in range(1, N + 1):
                if X_[oX+JX] != complex(0.0, 0.0):
                    TEMP = ALPHA*X_[oX+JX].conjugate()
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real + (TEMP*X_[oX+JX]).real)
                    IX = JX
                    for I in range(J + 1, N + 1):
                        IX = IX + INCX
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + X_[oX+IX]*TEMP
                else:
                    A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real)
                JX = JX + INCX
    return
