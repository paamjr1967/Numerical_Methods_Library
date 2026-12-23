from .._rt import _sign
from .dasum import dasum
from .daxpy import daxpy
from .dscal import dscal

def dtrco(_T, _LDT, _N, _RCOND, _Z, _JOB):
    """Estimate the condition number of a triangular matrix."""
    LDT = _LDT[0][_LDT[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    JOB = _JOB[0][_JOB[1]]
    W = WK = WKM = EK = TNORM = YNORM = S = SM = 0.0
    I1 = J = J1 = J2 = K = KK = L = 0
    LOWER = False
    T_, oT_ = _T
    s1T = LDT
    oT = oT_ - s1T - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    LOWER = JOB == 0
    TNORM = 0.0
    for J in range(1, N + 1):
        L = J
        if LOWER:
            L = N + 1 - J
        I1 = 1
        if LOWER:
            I1 = J
        TNORM = max(TNORM, dasum(([L], 0), (T_, oT+I1+J*s1T), ([1], 0)))
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    for KK in range(1, N + 1):
        K = KK
        if LOWER:
            K = N + 1 - KK
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= abs(T_[oT+K+K*s1T]):
            S = abs(T_[oT+K+K*s1T])/abs(EK - Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        if T_[oT+K+K*s1T] != 0.0:
            WK = WK/T_[oT+K+K*s1T]
            WKM = WKM/T_[oT+K+K*s1T]
        else:
            WK = 1.0
            WKM = 1.0
        if KK != N:
            J1 = K + 1
            if LOWER:
                J1 = 1
            J2 = N
            if LOWER:
                J2 = K - 1
            for J in range(J1, J2 + 1):
                SM = SM + abs(Z_[oZ+J] + WKM*T_[oT+K+J*s1T])
                Z_[oZ+J] = Z_[oZ+J] + WK*T_[oT+K+J*s1T]
                S = S + abs(Z_[oZ+J])
            if not S >= SM:
                W = WKM - WK
                WK = WKM
                for J in range(J1, J2 + 1):
                    Z_[oZ+J] = Z_[oZ+J] + W*T_[oT+K+J*s1T]
        Z_[oZ+K] = WK
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    for KK in range(1, N + 1):
        K = N + 1 - KK
        if LOWER:
            K = KK
        if not abs(Z_[oZ+K]) <= abs(T_[oT+K+K*s1T]):
            S = abs(T_[oT+K+K*s1T])/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        if T_[oT+K+K*s1T] != 0.0:
            Z_[oZ+K] = Z_[oZ+K]/T_[oT+K+K*s1T]
        if T_[oT+K+K*s1T] == 0.0:
            Z_[oZ+K] = 1.0
        I1 = 1
        if LOWER:
            I1 = K + 1
        if not KK >= N:
            W = -Z_[oZ+K]
            daxpy(([N - KK], 0), ([W], 0), (T_, oT+I1+K*s1T), ([1], 0), (Z_, oZ+I1), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if TNORM != 0.0:
        RCOND_[oRCOND] = YNORM/TNORM
    if TNORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
