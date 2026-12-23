from .caxpy import caxpy
from .cdotc import cdotc
from .cppfa import cppfa
from .csscal import csscal
from .scasum import scasum

def cppco(_AP, _N, _RCOND, _Z, _INFO):
    """Factor a complex Hermitian positive definite matrix stored in packed form and estimate the condition number of the matrix."""
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_, oINFO = _INFO
    EK = T = WK = WKM = ZDUM = ZDUM2 = complex(0.0, 0.0)
    ANORM = S = SM = YNORM = 0.0
    I = IJ = J = JM1 = J1 = K = KB = KJ = KK = KP1 = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    def CSIGN1(ZDUM_f, ZDUM2_f): return CABS1(ZDUM_f)*(ZDUM2_f/CABS1(ZDUM2_f))
    J1 = 1
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(scasum(([J], 0), (AP_, oAP+J1), ([1], 0)), 0.0)
        IJ = J1
        J1 = J1 + J
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                Z_[oZ+I] = complex(Z_[oZ+I].real + CABS1(AP_[oAP+IJ]), 0.0)
                IJ = IJ + 1
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J].real)
    cppfa(_AP, _N, _INFO)
    if INFO_[oINFO] != 0:
        return
    EK = complex(1.0, 0.0)
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(0.0, 0.0)
    KK = 0
    _r1 = range(1, N + 1)
    for K in _r1:
        KK = KK + K
        if CABS1(Z_[oZ+K]) != 0.0:
            EK = CSIGN1(EK, -Z_[oZ+K])
        if not CABS1(EK - Z_[oZ+K]) <= AP_[oAP+KK].real:
            S = AP_[oAP+KK].real/CABS1(EK - Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            EK = complex(S, 0.0)*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = CABS1(WK)
        SM = CABS1(WKM)
        WK = WK/AP_[oAP+KK]
        WKM = WKM/AP_[oAP+KK]
        KP1 = K + 1
        KJ = KK + K
        if not KP1 > N:
            for J in range(KP1, N + 1):
                SM = SM + CABS1(Z_[oZ+J] + WKM*AP_[oAP+KJ].conjugate())
                Z_[oZ+J] = Z_[oZ+J] + WK*AP_[oAP+KJ].conjugate()
                S = S + CABS1(Z_[oZ+J])
                KJ = KJ + J
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                KJ = KK + K
                for J in range(KP1, N + 1):
                    Z_[oZ+J] = Z_[oZ+J] + T*AP_[oAP+KJ].conjugate()
                    KJ = KJ + J
        Z_[oZ+K] = WK
    else: K = _r1.start + len(_r1)*_r1.step
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not CABS1(Z_[oZ+K]) <= AP_[oAP+KK].real:
            S = AP_[oAP+KK].real/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
        Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
        KK = KK - K
        T = -Z_[oZ+K]
        caxpy(([K - 1], 0), ([T], 0), (AP_, oAP+KK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r2 = range(1, N + 1)
    for K in _r2:
        Z_[oZ+K] = Z_[oZ+K] - cdotc(([K - 1], 0), (AP_, oAP+KK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
        KK = KK + K
        if not CABS1(Z_[oZ+K]) <= AP_[oAP+KK].real:
            S = AP_[oAP+KK].real/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not CABS1(Z_[oZ+K]) <= AP_[oAP+KK].real:
            S = AP_[oAP+KK].real/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
        KK = KK - K
        T = -Z_[oZ+K]
        caxpy(([K - 1], 0), ([T], 0), (AP_, oAP+KK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
