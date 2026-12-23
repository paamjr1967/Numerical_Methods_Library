from .._rt import _sign
from .sasum import sasum
from .saxpy import saxpy
from .sdot import sdot
from .sgefa import sgefa
from .sscal import sscal

def sgeco(_A, _LDA, _N, _IPVT, _RCOND, _Z):
    """Factor a matrix using Gaussian elimination and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    EK = T = WK = WKM = ANORM = S = SM = YNORM = 0.0
    J = K = KB = KP1 = L = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, sasum(_N, (A_, oA+J*s1A+1), ([1], 0)))
    sgefa(_A, _LDA, _N, _IPVT, (INFO_, 0))
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    _r1 = range(1, N + 1)
    for K in _r1:
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= abs(A_[oA+K+K*s1A]):
            S = abs(A_[oA+K+K*s1A])/abs(EK - Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        if A_[oA+K+K*s1A] != 0.0:
            WK = WK/A_[oA+K+K*s1A]
            WKM = WKM/A_[oA+K+K*s1A]
        else:
            WK = 1.0
            WKM = 1.0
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
        if K < N:
            Z_[oZ+K] = Z_[oZ+K] + sdot(([N - K], 0), (A_, oA+K+K*s1A+1), ([1], 0), (Z_, oZ+K+1), ([1], 0))
        if not abs(Z_[oZ+K]) <= 1.0:
            S = 1.0/abs(Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
        L = IPVT_[oIPVT+K]
        T = Z_[oZ+L]
        Z_[oZ+L] = Z_[oZ+K]
        Z_[oZ+K] = T
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r2 = range(1, N + 1)
    for K in _r2:
        L = IPVT_[oIPVT+K]
        T = Z_[oZ+L]
        Z_[oZ+L] = Z_[oZ+K]
        Z_[oZ+K] = T
        if K < N:
            saxpy(([N - K], 0), ([T], 0), (A_, oA+K+K*s1A+1), ([1], 0), (Z_, oZ+K+1), ([1], 0))
        if not abs(Z_[oZ+K]) <= 1.0:
            S = 1.0/abs(Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= abs(A_[oA+K+K*s1A]):
            S = abs(A_[oA+K+K*s1A])/abs(Z_[oZ+K])
            sscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        if A_[oA+K+K*s1A] != 0.0:
            Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
        if A_[oA+K+K*s1A] == 0.0:
            Z_[oZ+K] = 1.0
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
