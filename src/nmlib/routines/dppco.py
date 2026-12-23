from .._rt import _sign
from .dasum import dasum
from .daxpy import daxpy
from .ddot import ddot
from .dppfa import dppfa
from .dscal import dscal

def dppco(_AP, _N, _RCOND, _Z, _INFO):
    """Factor a symmetric positive definite matrix stored in packed form and estimate the condition number of the matrix."""
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_, oINFO = _INFO
    EK = T = WK = WKM = ANORM = S = SM = YNORM = 0.0
    I = IJ = J = JM1 = J1 = K = KB = KJ = KK = KP1 = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    J1 = 1
    for J in range(1, N + 1):
        Z_[oZ+J] = dasum(([J], 0), (AP_, oAP+J1), ([1], 0))
        IJ = J1
        J1 = J1 + J
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                Z_[oZ+I] = Z_[oZ+I] + abs(AP_[oAP+IJ])
                IJ = IJ + 1
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J])
    dppfa(_AP, _N, _INFO)
    if INFO_[oINFO] != 0:
        return
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    KK = 0
    _r1 = range(1, N + 1)
    for K in _r1:
        KK = KK + K
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= AP_[oAP+KK]:
            S = AP_[oAP+KK]/abs(EK - Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        WK = WK/AP_[oAP+KK]
        WKM = WKM/AP_[oAP+KK]
        KP1 = K + 1
        KJ = KK + K
        if not KP1 > N:
            for J in range(KP1, N + 1):
                SM = SM + abs(Z_[oZ+J] + WKM*AP_[oAP+KJ])
                Z_[oZ+J] = Z_[oZ+J] + WK*AP_[oAP+KJ]
                S = S + abs(Z_[oZ+J])
                KJ = KJ + J
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                KJ = KK + K
                for J in range(KP1, N + 1):
                    Z_[oZ+J] = Z_[oZ+J] + T*AP_[oAP+KJ]
                    KJ = KJ + J
        Z_[oZ+K] = WK
    else: K = _r1.start + len(_r1)*_r1.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= AP_[oAP+KK]:
            S = AP_[oAP+KK]/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
        Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
        KK = KK - K
        T = -Z_[oZ+K]
        daxpy(([K - 1], 0), ([T], 0), (AP_, oAP+KK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r2 = range(1, N + 1)
    for K in _r2:
        Z_[oZ+K] = Z_[oZ+K] - ddot(([K - 1], 0), (AP_, oAP+KK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
        KK = KK + K
        if not abs(Z_[oZ+K]) <= AP_[oAP+KK]:
            S = AP_[oAP+KK]/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= AP_[oAP+KK]:
            S = AP_[oAP+KK]/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
        KK = KK - K
        T = -Z_[oZ+K]
        daxpy(([K - 1], 0), ([T], 0), (AP_, oAP+KK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
