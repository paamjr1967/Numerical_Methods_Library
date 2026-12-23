from .._rt import _sign
from .sasum import sasum
from .saxpy import saxpy
from .sdot import sdot
from .spofa import spofa
from .sscal import sscal

def spoco(_A, _LDA, _N, _RCOND, _Z, _INFO):
    """Factor a real symmetric positive definite matrix and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_, oINFO = _INFO
    EK = T = WK = WKM = ANORM = S = SM = YNORM = 0.0
    I = J = JM1 = K = KB = KP1 = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    for J in range(1, N + 1):
        Z_[oZ+J] = sasum(([J], 0), (A_, oA+J*s1A+1), ([1], 0))
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                Z_[oZ+I] = Z_[oZ+I] + abs(A_[oA+I+J*s1A])
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J])
    spofa(_A, _LDA, _N, _INFO)
    if INFO_[oINFO] != 0:
        return
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    _r1 = range(1, N + 1)
    for K in _r1:
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= A_[oA+K+K*s1A]:
            S = A_[oA+K+K*s1A]/abs(EK - Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        WK = WK/A_[oA+K+K*s1A]
        WKM = WKM/A_[oA+K+K*s1A]
        KP1 = K + 1
        if not KP1 > N:
            for J in range(KP1, N + 1):
                SM = SM + abs(Z_[oZ+J] + WKM*A_[oA+K+J*s1A])
                Z_[oZ+J] = Z_[oZ+J] + WK*A_[oA+K+J*s1A]
                S = S + abs(Z_[oZ+J])
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                for J in range(KP1, N + 1):
                    Z_[oZ+J] = Z_[oZ+J] + T*A_[oA+K+J*s1A]
        Z_[oZ+K] = WK
    else: K = _r1.start + len(_r1)*_r1.step
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= A_[oA+K+K*s1A]:
            S = A_[oA+K+K*s1A]/abs(Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
        Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
        T = -Z_[oZ+K]
        saxpy(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r2 = range(1, N + 1)
    for K in _r2:
        Z_[oZ+K] = Z_[oZ+K] - sdot(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
        if not abs(Z_[oZ+K]) <= A_[oA+K+K*s1A]:
            S = A_[oA+K+K*s1A]/abs(Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= A_[oA+K+K*s1A]:
            S = A_[oA+K+K*s1A]/abs(Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
        T = -Z_[oZ+K]
        saxpy(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
