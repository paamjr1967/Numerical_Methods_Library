from .._rt import _sign
from .dasum import dasum
from .daxpy import daxpy
from .ddot import ddot
from .dnbfa import dnbfa
from .dscal import dscal

def dnbco(_ABE, _LDA, _N, _ML, _MU, _IPVT, _RCOND, _Z):
    """Factor a band matrix using Gaussian elimination and estimate the condition number."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    EK = T = WK = WKM = ANORM = S = SM = YNORM = 0.0
    I = J = JU = K = KB = KP1 = L = LDB = LM = LZ = M = ML1 = 0
    MM = NL = NU = 0
    ABE_, oABE_ = _ABE
    s1ABE = LDA
    oABE = oABE_ - s1ABE - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    ML1 = ML + 1
    LDB = LDA - 1
    ANORM = 0.0
    for J in range(1, N + 1):
        NU = min(MU, J - 1)
        NL = min(ML, N - J)
        L = 1 + NU + NL
        ANORM = max(ANORM, dasum(([L], 0), (ABE_, oABE+J + NL+(ML1 - NL)*s1ABE), ([LDB], 0)))
    dnbfa(_ABE, _LDA, _N, _ML, _MU, _IPVT, (INFO_, 0))
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    M = ML + MU + 1
    JU = 0
    _r1 = range(1, N + 1)
    for K in _r1:
        if Z_[oZ+K] != 0.0:
            EK = _sign(EK, -Z_[oZ+K])
        if not abs(EK - Z_[oZ+K]) <= abs(ABE_[oABE+K+ML1*s1ABE]):
            S = abs(ABE_[oABE+K+ML1*s1ABE])/abs(EK - Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            EK = S*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = abs(WK)
        SM = abs(WKM)
        if ABE_[oABE+K+ML1*s1ABE] != 0.0:
            WK = WK/ABE_[oABE+K+ML1*s1ABE]
            WKM = WKM/ABE_[oABE+K+ML1*s1ABE]
        else:
            WK = 1.0
            WKM = 1.0
        KP1 = K + 1
        JU = min(max(JU, MU + IPVT_[oIPVT+K]), N)
        MM = ML1
        if not KP1 > JU:
            for I in range(KP1, JU + 1):
                MM = MM + 1
                SM = SM + abs(Z_[oZ+I] + WKM*ABE_[oABE+K+MM*s1ABE])
                Z_[oZ+I] = Z_[oZ+I] + WK*ABE_[oABE+K+MM*s1ABE]
                S = S + abs(Z_[oZ+I])
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                MM = ML1
                for I in range(KP1, JU + 1):
                    MM = MM + 1
                    Z_[oZ+I] = Z_[oZ+I] + T*ABE_[oABE+K+MM*s1ABE]
        Z_[oZ+K] = WK
    else: K = _r1.start + len(_r1)*_r1.step
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        NL = min(ML, N - K)
        if K < N:
            Z_[oZ+K] = Z_[oZ+K] + ddot(([NL], 0), (ABE_, oABE+K + NL+(ML1 - NL)*s1ABE), ([-LDB], 0), (Z_, oZ+K+1), ([1], 0))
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
        NL = min(ML, N - K)
        if K < N:
            daxpy(([NL], 0), ([T], 0), (ABE_, oABE+K + NL+(ML1 - NL)*s1ABE), ([-LDB], 0), (Z_, oZ+K+1), ([1], 0))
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
        if not abs(Z_[oZ+K]) <= abs(ABE_[oABE+K+ML1*s1ABE]):
            S = abs(ABE_[oABE+K+ML1*s1ABE])/abs(Z_[oZ+K])
            dscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        if ABE_[oABE+K+ML1*s1ABE] != 0.0:
            Z_[oZ+K] = Z_[oZ+K]/ABE_[oABE+K+ML1*s1ABE]
        if ABE_[oABE+K+ML1*s1ABE] == 0.0:
            Z_[oZ+K] = 1.0
        LM = min(K, M) - 1
        LZ = K - LM
        T = -Z_[oZ+K]
        daxpy(([LM], 0), ([T], 0), (ABE_, oABE+K+(ML + 2)*s1ABE-1), ([-LDB], 0), (Z_, oZ+LZ), ([1], 0))
    S = 1.0/dasum(_N, _Z, ([1], 0))
    dscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
