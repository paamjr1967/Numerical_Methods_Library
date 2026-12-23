from .caxpy import caxpy
from .csscal import csscal
from .scasum import scasum

def ctrco(_T, _LDT, _N, _RCOND, _Z, _JOB):
    """Estimate the condition number of a triangular matrix."""
    LDT = _LDT[0][_LDT[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    JOB = _JOB[0][_JOB[1]]
    W = WK = WKM = EK = ZDUM = ZDUM1 = ZDUM2 = complex(0.0, 0.0)
    TNORM = YNORM = S = SM = 0.0
    I1 = J = J1 = J2 = K = KK = L = 0
    LOWER = False
    T_, oT_ = _T
    s1T = LDT
    oT = oT_ - s1T - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    def CSIGN1(ZDUM1_f, ZDUM2_f): return CABS1(ZDUM1_f)*(ZDUM2_f/CABS1(ZDUM2_f))
    LOWER = JOB == 0
    TNORM = 0.0
    for J in range(1, N + 1):
        L = J
        if LOWER:
            L = N + 1 - J
        I1 = 1
        if LOWER:
            I1 = J
        TNORM = max(TNORM, scasum(([L], 0), (T_, oT+I1+J*s1T), ([1], 0)))
    EK = complex(1.0, 0.0)
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(0.0, 0.0)
    for KK in range(1, N + 1):
        K = KK
        if LOWER:
            K = N + 1 - KK
        if CABS1(Z_[oZ+K]) != 0.0:
            EK = CSIGN1(EK, -Z_[oZ+K])
        if not CABS1(EK - Z_[oZ+K]) <= CABS1(T_[oT+K+K*s1T]):
            S = CABS1(T_[oT+K+K*s1T])/CABS1(EK - Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            EK = complex(S, 0.0)*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = CABS1(WK)
        SM = CABS1(WKM)
        if CABS1(T_[oT+K+K*s1T]) != 0.0:
            WK = WK/T_[oT+K+K*s1T].conjugate()
            WKM = WKM/T_[oT+K+K*s1T].conjugate()
        else:
            WK = complex(1.0, 0.0)
            WKM = complex(1.0, 0.0)
        if KK != N:
            J1 = K + 1
            if LOWER:
                J1 = 1
            J2 = N
            if LOWER:
                J2 = K - 1
            for J in range(J1, J2 + 1):
                SM = SM + CABS1(Z_[oZ+J] + WKM*T_[oT+K+J*s1T].conjugate())
                Z_[oZ+J] = Z_[oZ+J] + WK*T_[oT+K+J*s1T].conjugate()
                S = S + CABS1(Z_[oZ+J])
            if not S >= SM:
                W = WKM - WK
                WK = WKM
                for J in range(J1, J2 + 1):
                    Z_[oZ+J] = Z_[oZ+J] + W*T_[oT+K+J*s1T].conjugate()
        Z_[oZ+K] = WK
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    for KK in range(1, N + 1):
        K = N + 1 - KK
        if LOWER:
            K = KK
        if not CABS1(Z_[oZ+K]) <= CABS1(T_[oT+K+K*s1T]):
            S = CABS1(T_[oT+K+K*s1T])/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        if CABS1(T_[oT+K+K*s1T]) != 0.0:
            Z_[oZ+K] = Z_[oZ+K]/T_[oT+K+K*s1T]
        if CABS1(T_[oT+K+K*s1T]) == 0.0:
            Z_[oZ+K] = complex(1.0, 0.0)
        I1 = 1
        if LOWER:
            I1 = K + 1
        if not KK >= N:
            W = -Z_[oZ+K]
            caxpy(([N - KK], 0), ([W], 0), (T_, oT+I1+K*s1T), ([1], 0), (Z_, oZ+I1), ([1], 0))
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if TNORM != 0.0:
        RCOND_[oRCOND] = YNORM/TNORM
    if TNORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
