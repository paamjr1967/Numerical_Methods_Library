from .._rt import _idiv
from .lsame import lsame
from .xerbla import xerbla

def ctpsv(_UPLO, _TRANS, _DIAG, _N, _AP, _X, _INCX):
    """Solve one of the systems of equations."""
    UPLO = _UPLO[0][_UPLO[1]]
    TRANS = _TRANS[0][_TRANS[1]]
    DIAG = _DIAG[0][_DIAG[1]]
    N = _N[0][_N[1]]
    INCX = _INCX[0][_INCX[1]]
    TEMP = complex(0.0, 0.0)
    I = INFO = IX = J = JX = K = KK = KX = 0
    NOCONJ = NOUNIT = False
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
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
    elif INCX == 0:
        INFO = 7
    if INFO != 0:
        xerbla((['CTPSV '], 0), ([INFO], 0))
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
            KK = _idiv(N*(N + 1), 2)
            if INCX == 1:
                for J in range(N, 0, -1):
                    if X_[oX+J] != complex(0.0, 0.0):
                        if NOUNIT:
                            X_[oX+J] = X_[oX+J]/AP_[oAP+KK]
                        TEMP = X_[oX+J]
                        K = KK - 1
                        for I in range(J - 1, 0, -1):
                            X_[oX+I] = X_[oX+I] - TEMP*AP_[oAP+K]
                            K = K - 1
                    KK = KK - J
            else:
                JX = KX + (N - 1)*INCX
                for J in range(N, 0, -1):
                    if X_[oX+JX] != complex(0.0, 0.0):
                        if NOUNIT:
                            X_[oX+JX] = X_[oX+JX]/AP_[oAP+KK]
                        TEMP = X_[oX+JX]
                        IX = JX
                        _r1 = range(KK - 1, KK - J, -1)
                        for K in _r1:
                            IX = IX - INCX
                            X_[oX+IX] = X_[oX+IX] - TEMP*AP_[oAP+K]
                        else: K = _r1.start + len(_r1)*_r1.step
                    JX = JX - INCX
                    KK = KK - J
        else:
            KK = 1
            if INCX == 1:
                for J in range(1, N + 1):
                    if X_[oX+J] != complex(0.0, 0.0):
                        if NOUNIT:
                            X_[oX+J] = X_[oX+J]/AP_[oAP+KK]
                        TEMP = X_[oX+J]
                        K = KK + 1
                        for I in range(J + 1, N + 1):
                            X_[oX+I] = X_[oX+I] - TEMP*AP_[oAP+K]
                            K = K + 1
                    KK = KK + (N - J + 1)
            else:
                JX = KX
                for J in range(1, N + 1):
                    if X_[oX+JX] != complex(0.0, 0.0):
                        if NOUNIT:
                            X_[oX+JX] = X_[oX+JX]/AP_[oAP+KK]
                        TEMP = X_[oX+JX]
                        IX = JX
                        _r2 = range(KK + 1, KK + N - J + 1)
                        for K in _r2:
                            IX = IX + INCX
                            X_[oX+IX] = X_[oX+IX] - TEMP*AP_[oAP+K]
                        else: K = _r2.start + len(_r2)*_r2.step
                    JX = JX + INCX
                    KK = KK + (N - J + 1)
    else:
        if lsame(_UPLO, (['U'], 0)):
            KK = 1
            if INCX == 1:
                for J in range(1, N + 1):
                    TEMP = X_[oX+J]
                    K = KK
                    if NOCONJ:
                        for I in range(1, J):
                            TEMP = TEMP - AP_[oAP+K]*X_[oX+I]
                            K = K + 1
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK + J-1]
                    else:
                        for I in range(1, J):
                            TEMP = TEMP - AP_[oAP+K].conjugate()*X_[oX+I]
                            K = K + 1
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK + J-1].conjugate()
                    X_[oX+J] = TEMP
                    KK = KK + J
            else:
                JX = KX
                for J in range(1, N + 1):
                    TEMP = X_[oX+JX]
                    IX = KX
                    if NOCONJ:
                        _r3 = range(KK, KK + J - 2 + 1)
                        for K in _r3:
                            TEMP = TEMP - AP_[oAP+K]*X_[oX+IX]
                            IX = IX + INCX
                        else: K = _r3.start + len(_r3)*_r3.step
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK + J-1]
                    else:
                        _r4 = range(KK, KK + J - 2 + 1)
                        for K in _r4:
                            TEMP = TEMP - AP_[oAP+K].conjugate()*X_[oX+IX]
                            IX = IX + INCX
                        else: K = _r4.start + len(_r4)*_r4.step
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK + J-1].conjugate()
                    X_[oX+JX] = TEMP
                    JX = JX + INCX
                    KK = KK + J
        else:
            KK = _idiv(N*(N + 1), 2)
            if INCX == 1:
                for J in range(N, 0, -1):
                    TEMP = X_[oX+J]
                    K = KK
                    if NOCONJ:
                        for I in range(N, J, -1):
                            TEMP = TEMP - AP_[oAP+K]*X_[oX+I]
                            K = K - 1
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK - N + J]
                    else:
                        for I in range(N, J, -1):
                            TEMP = TEMP - AP_[oAP+K].conjugate()*X_[oX+I]
                            K = K - 1
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK - N + J].conjugate()
                    X_[oX+J] = TEMP
                    KK = KK - (N - J + 1)
            else:
                KX = KX + (N - 1)*INCX
                JX = KX
                for J in range(N, 0, -1):
                    TEMP = X_[oX+JX]
                    IX = KX
                    if NOCONJ:
                        _r5 = range(KK, KK - (N - (J + 1)) - 1, -1)
                        for K in _r5:
                            TEMP = TEMP - AP_[oAP+K]*X_[oX+IX]
                            IX = IX - INCX
                        else: K = _r5.start + len(_r5)*_r5.step
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK - N + J]
                    else:
                        _r6 = range(KK, KK - (N - (J + 1)) - 1, -1)
                        for K in _r6:
                            TEMP = TEMP - AP_[oAP+K].conjugate()*X_[oX+IX]
                            IX = IX - INCX
                        else: K = _r6.start + len(_r6)*_r6.step
                        if NOUNIT:
                            TEMP = TEMP/AP_[oAP+KK - N + J].conjugate()
                    X_[oX+JX] = TEMP
                    JX = JX - INCX
                    KK = KK - (N - J + 1)
    return
