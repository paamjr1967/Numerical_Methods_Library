from .._rt import _sign
from .dasum import dasum
from .daxpy import daxpy
from .ddot import ddot
from .dpbfa import dpbfa
from .dscal import dscal

def dpbco(_ABD, _LDA, _N, _M, _RCOND, _Z, _INFO):
    """Factor a real symmetric positive definite matrix stored in band form and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    RCOND_, oRCOND = _RCOND
    INFO_, oINFO = _INFO
    EK = T = WK = WKM = ANORM = S = SM = YNORM = 0.0
    I = J = J2 = K = KB = KP1 = L = LA = LB = LM = MU = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    for J in range(1, N + 1):
        L = min(J, M + 1)
        MU = max(M + 2 - J, 1)
        Z_[oZ+J] = dasum(([L], 0), (ABD_, oABD+MU+J*s1ABD), ([1], 0))
        K = J - L
        if not M < MU:
            _r1 = range(MU, M + 1)
            for I in _r1:
                K = K + 1
                Z_[oZ+K] = Z_[oZ+K] + abs(ABD_[oABD+I+J*s1ABD])
            else: I = _r1.start + len(_r1)*_r1.step
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J])
    dpbfa(_ABD, _LDA, _N, _M, _INFO)
    if INFO_[oINFO] != 0:
        return
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    _r2 = range(1, N + 1)
    for K in _r2:
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1]:
            S = ABD_[oABD+M+K*s1ABD+1]/abs(EK - Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        WK = WK/ABD_[oABD+M+K*s1ABD+1]
        WKM = WKM/ABD_[oABD+M+K*s1ABD+1]
        KP1 = K + 1
        J2 = min(K + M, N)
        I = M + 1
        if not KP1 > J2:
            for J in range(KP1, J2 + 1):
                I = I - 1
                SM = SM + abs(Z_[oZ+J] + WKM*ABD_[oABD+I+J*s1ABD])
                Z_[oZ+J] = Z_[oZ+J] + WK*ABD_[oABD+I+J*s1ABD]
                S = S + abs(Z_[oZ+J])
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                I = M + 1
                for J in range(KP1, J2 + 1):
                    I = I - 1
                    Z_[oZ+J] = Z_[oZ+J] + T*ABD_[oABD+I+J*s1ABD]
        Z_[oZ+K] = WK
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1]:
            S = ABD_[oABD+M+K*s1ABD+1]/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
        Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD+1]
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        T = -Z_[oZ+K]
        daxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LB), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r3 = range(1, N + 1)
    for K in _r3:
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        Z_[oZ+K] = Z_[oZ+K] - ddot(([LM], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LB), ([1], 0))
        if not abs(Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1]:
            S = ABD_[oABD+M+K*s1ABD+1]/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD+1]
    else: K = _r3.start + len(_r3)*_r3.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1]:
            S = ABD_[oABD+M+K*s1ABD+1]/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD+1]
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        T = -Z_[oZ+K]
        daxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LB), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
