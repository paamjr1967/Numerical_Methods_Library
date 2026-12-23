from .._rt import _sign
from .dasum import dasum
from .daxpy import daxpy
from .ddot import ddot
from .dgbfa import dgbfa
from .dscal import dscal

def dgbco(_ABD, _LDA, _N, _ML, _MU, _IPVT, _RCOND, _Z):
    """Factor a band matrix by Gaussian elimination and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    EK = T = WK = WKM = ANORM = S = SM = YNORM = 0.0
    IS = J = JU = K = KB = KP1 = L = LA = LM = LZ = M = MM = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    ANORM = 0.0
    L = ML + 1
    IS = L + MU
    for J in range(1, N + 1):
        ANORM = max(ANORM, dasum(([L], 0), (ABD_, oABD+IS+J*s1ABD), ([1], 0)))
        if IS > ML + 1:
            IS = IS - 1
        if J <= MU:
            L = L + 1
        if J >= N - ML:
            L = L - 1
    dgbfa(_ABD, _LDA, _N, _ML, _MU, _IPVT, (INFO_, 0))
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    M = ML + MU + 1
    JU = 0
    _r1 = range(1, N + 1)
    for K in _r1:
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= abs(ABD_[oABD+M+K*s1ABD]):
            S = abs(ABD_[oABD+M+K*s1ABD])/abs(EK - Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        if ABD_[oABD+M+K*s1ABD] != 0.0:
            WK = WK/ABD_[oABD+M+K*s1ABD]
            WKM = WKM/ABD_[oABD+M+K*s1ABD]
        else:
            WK = 1.0
            WKM = 1.0
        KP1 = K + 1
        JU = min(max(JU, MU + IPVT_[oIPVT+K]), N)
        MM = M
        if not KP1 > JU:
            for J in range(KP1, JU + 1):
                MM = MM - 1
                SM = SM + abs(Z_[oZ+J] + WKM*ABD_[oABD+MM+J*s1ABD])
                Z_[oZ+J] = Z_[oZ+J] + WK*ABD_[oABD+MM+J*s1ABD]
                S = S + abs(Z_[oZ+J])
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                MM = M
                for J in range(KP1, JU + 1):
                    MM = MM - 1
                    Z_[oZ+J] = Z_[oZ+J] + T*ABD_[oABD+MM+J*s1ABD]
        Z_[oZ+K] = WK
    else: K = _r1.start + len(_r1)*_r1.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        LM = min(ML, N - K)
        if K < N:
            Z_[oZ+K] = Z_[oZ+K] + ddot(([LM], 0), (ABD_, oABD+M+K*s1ABD+1), ([1], 0), (Z_, oZ+K+1), ([1], 0))
        if not abs(Z_[oZ+K]) <= 1.0:
            S = 1.0/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
        L = IPVT_[oIPVT+K]
        T = Z_[oZ+L]
        Z_[oZ+L] = Z_[oZ+K]
        Z_[oZ+K] = T
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r2 = range(1, N + 1)
    for K in _r2:
        L = IPVT_[oIPVT+K]
        T = Z_[oZ+L]
        Z_[oZ+L] = Z_[oZ+K]
        Z_[oZ+K] = T
        LM = min(ML, N - K)
        if K < N:
            daxpy(([LM], 0), ([T], 0), (ABD_, oABD+M+K*s1ABD+1), ([1], 0), (Z_, oZ+K+1), ([1], 0))
        if not abs(Z_[oZ+K]) <= 1.0:
            S = 1.0/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not abs(Z_[oZ+K]) <= abs(ABD_[oABD+M+K*s1ABD]):
            S = abs(ABD_[oABD+M+K*s1ABD])/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        if ABD_[oABD+M+K*s1ABD] != 0.0:
            Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD]
        if ABD_[oABD+M+K*s1ABD] == 0.0:
            Z_[oZ+K] = 1.0
        LM = min(K, M) - 1
        LA = M - LM
        LZ = K - LM
        T = -Z_[oZ+K]
        daxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LZ), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
