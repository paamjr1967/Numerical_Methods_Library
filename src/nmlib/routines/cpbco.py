from .caxpy import caxpy
from .cdotc import cdotc
from .cpbfa import cpbfa
from .csscal import csscal
from .scasum import scasum

def cpbco(_ABD, _LDA, _N, _M, _RCOND, _Z, _INFO):
    """Factor a complex Hermitian positive definite matrix stored in band form and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    RCOND_, oRCOND = _RCOND
    INFO_, oINFO = _INFO
    EK = T = WK = WKM = ZDUM = ZDUM2 = complex(0.0, 0.0)
    ANORM = S = SM = YNORM = 0.0
    I = J = J2 = K = KB = KP1 = L = LA = LB = LM = MU = 0
    ABD_, oABD_ = _ABD
    s1ABD = LDA
    oABD = oABD_ - s1ABD - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    def CSIGN1(ZDUM_f, ZDUM2_f): return CABS1(ZDUM_f)*(ZDUM2_f/CABS1(ZDUM2_f))
    for J in range(1, N + 1):
        L = min(J, M + 1)
        MU = max(M + 2 - J, 1)
        Z_[oZ+J] = complex(scasum(([L], 0), (ABD_, oABD+MU+J*s1ABD), ([1], 0)), 0.0)
        K = J - L
        if not M < MU:
            _r1 = range(MU, M + 1)
            for I in _r1:
                K = K + 1
                Z_[oZ+K] = complex(Z_[oZ+K].real + CABS1(ABD_[oABD+I+J*s1ABD]), 0.0)
            else: I = _r1.start + len(_r1)*_r1.step
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J].real)
    cpbfa(_ABD, _LDA, _N, _M, _INFO)
    if INFO_[oINFO] != 0:
        return
    EK = complex(1.0, 0.0)
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(0.0, 0.0)
    _r2 = range(1, N + 1)
    for K in _r2:
        if CABS1(Z_[oZ+K]) != 0.0:
            EK = CSIGN1(EK, -Z_[oZ+K])
        if not CABS1(EK - Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1].real:
            S = ABD_[oABD+M+K*s1ABD+1].real/CABS1(EK - Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            EK = complex(S, 0.0)*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = CABS1(WK)
        SM = CABS1(WKM)
        WK = WK/ABD_[oABD+M+K*s1ABD+1]
        WKM = WKM/ABD_[oABD+M+K*s1ABD+1]
        KP1 = K + 1
        J2 = min(K + M, N)
        I = M + 1
        if not KP1 > J2:
            for J in range(KP1, J2 + 1):
                I = I - 1
                SM = SM + CABS1(Z_[oZ+J] + WKM*ABD_[oABD+I+J*s1ABD].conjugate())
                Z_[oZ+J] = Z_[oZ+J] + WK*ABD_[oABD+I+J*s1ABD].conjugate()
                S = S + CABS1(Z_[oZ+J])
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                I = M + 1
                for J in range(KP1, J2 + 1):
                    I = I - 1
                    Z_[oZ+J] = Z_[oZ+J] + T*ABD_[oABD+I+J*s1ABD].conjugate()
        Z_[oZ+K] = WK
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not CABS1(Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1].real:
            S = ABD_[oABD+M+K*s1ABD+1].real/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
        Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD+1]
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        T = -Z_[oZ+K]
        caxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LB), ([1], 0))
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r3 = range(1, N + 1)
    for K in _r3:
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        Z_[oZ+K] = Z_[oZ+K] - cdotc(([LM], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LB), ([1], 0))
        if not CABS1(Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1].real:
            S = ABD_[oABD+M+K*s1ABD+1].real/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD+1]
    else: K = _r3.start + len(_r3)*_r3.step
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not CABS1(Z_[oZ+K]) <= ABD_[oABD+M+K*s1ABD+1].real:
            S = ABD_[oABD+M+K*s1ABD+1].real/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/ABD_[oABD+M+K*s1ABD+1]
        LM = min(K - 1, M)
        LA = M + 1 - LM
        LB = K - LM
        T = -Z_[oZ+K]
        caxpy(([LM], 0), ([T], 0), (ABD_, oABD+LA+K*s1ABD), ([1], 0), (Z_, oZ+LB), ([1], 0))
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
