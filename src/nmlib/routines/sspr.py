from .lsame import lsame
from .xerbla import xerbla

def sspr(_UPLO, _N, _ALPHA, _X, _INCX, _AP):
    """Performs the symmetric rank 1 operation."""
    UPLO = _UPLO[0][_UPLO[1]]
    N = _N[0][_N[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    INCX = _INCX[0][_INCX[1]]
    TEMP = 0.0
    I = INFO = IX = J = JX = K = KK = KX = 0
    X_, oX_ = _X
    oX = oX_ - 1
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    INFO = 0
    if not lsame(_UPLO, (['U'], 0)) and not lsame(_UPLO, (['L'], 0)):
        INFO = 1
    elif N < 0:
        INFO = 2
    elif INCX == 0:
        INFO = 5
    if INFO != 0:
        xerbla((['SSPR  '], 0), ([INFO], 0))
        return
    if N == 0 or ALPHA == 0.0:
        return
    if INCX <= 0:
        KX = 1 - (N - 1)*INCX
    elif INCX != 1:
        KX = 1
    KK = 1
    if lsame(_UPLO, (['U'], 0)):
        if INCX == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != 0.0:
                    TEMP = ALPHA*X_[oX+J]
                    K = KK
                    for I in range(1, J + 1):
                        AP_[oAP+K] = AP_[oAP+K] + X_[oX+I]*TEMP
                        K = K + 1
                KK = KK + J
        else:
            JX = KX
            for J in range(1, N + 1):
                if X_[oX+JX] != 0.0:
                    TEMP = ALPHA*X_[oX+JX]
                    IX = KX
                    _r1 = range(KK, KK + J)
                    for K in _r1:
                        AP_[oAP+K] = AP_[oAP+K] + X_[oX+IX]*TEMP
                        IX = IX + INCX
                    else: K = _r1.start + len(_r1)*_r1.step
                JX = JX + INCX
                KK = KK + J
    else:
        if INCX == 1:
            for J in range(1, N + 1):
                if X_[oX+J] != 0.0:
                    TEMP = ALPHA*X_[oX+J]
                    K = KK
                    for I in range(J, N + 1):
                        AP_[oAP+K] = AP_[oAP+K] + X_[oX+I]*TEMP
                        K = K + 1
                KK = KK + N - J + 1
        else:
            JX = KX
            for J in range(1, N + 1):
                if X_[oX+JX] != 0.0:
                    TEMP = ALPHA*X_[oX+JX]
                    IX = JX
                    _r2 = range(KK, KK + N - J + 1)
                    for K in _r2:
                        AP_[oAP+K] = AP_[oAP+K] + X_[oX+IX]*TEMP
                        IX = IX + INCX
                    else: K = _r2.start + len(_r2)*_r2.step
                JX = JX + INCX
                KK = KK + N - J + 1
    return
