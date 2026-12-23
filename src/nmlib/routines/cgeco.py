from .caxpy import caxpy
from .cdotc import cdotc
from .cgefa import cgefa
from .csscal import csscal
from .scasum import scasum

def cgeco(_A, _LDA, _N, _IPVT, _RCOND, _Z):
    """Factor a matrix using Gaussian elimination and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    EK = T = WK = WKM = ZDUM = ZDUM1 = ZDUM2 = complex(0.0, 0.0)
    ANORM = S = SM = YNORM = 0.0
    J = K = KB = KP1 = L = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    def CSIGN1(ZDUM1_f, ZDUM2_f): return CABS1(ZDUM1_f)*(ZDUM2_f/CABS1(ZDUM2_f))
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, scasum(_N, (A_, oA+J*s1A+1), ([1], 0)))
    cgefa(_A, _LDA, _N, _IPVT, (INFO_, 0))
    EK = complex(1.0, 0.0)
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(0.0, 0.0)
    _r1 = range(1, N + 1)
    for K in _r1:
        if CABS1(Z_[oZ+K]) != 0.0:
            EK = CSIGN1(EK, -Z_[oZ+K])
        if not CABS1(EK - Z_[oZ+K]) <= CABS1(A_[oA+K+K*s1A]):
            S = CABS1(A_[oA+K+K*s1A])/CABS1(EK - Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            EK = complex(S, 0.0)*EK
        WK = EK - Z_[oZ+K]
        WKM = -EK - Z_[oZ+K]
        S = CABS1(WK)
        SM = CABS1(WKM)
        if CABS1(A_[oA+K+K*s1A]) != 0.0:
            WK = WK/A_[oA+K+K*s1A].conjugate()
            WKM = WKM/A_[oA+K+K*s1A].conjugate()
        else:
            WK = complex(1.0, 0.0)
            WKM = complex(1.0, 0.0)
        KP1 = K + 1
        if not KP1 > N:
            for J in range(KP1, N + 1):
                SM = SM + CABS1(Z_[oZ+J] + WKM*A_[oA+K+J*s1A].conjugate())
                Z_[oZ+J] = Z_[oZ+J] + WK*A_[oA+K+J*s1A].conjugate()
                S = S + CABS1(Z_[oZ+J])
            if not S >= SM:
                T = WKM - WK
                WK = WKM
                for J in range(KP1, N + 1):
                    Z_[oZ+J] = Z_[oZ+J] + T*A_[oA+K+J*s1A].conjugate()
        Z_[oZ+K] = WK
    else: K = _r1.start + len(_r1)*_r1.step
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if K < N:
            Z_[oZ+K] = Z_[oZ+K] + cdotc(([N - K], 0), (A_, oA+K+K*s1A+1), ([1], 0), (Z_, oZ+K+1), ([1], 0))
        if not CABS1(Z_[oZ+K]) <= 1.0:
            S = 1.0/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
        L = IPVT_[oIPVT+K]
        T = Z_[oZ+L]
        Z_[oZ+L] = Z_[oZ+K]
        Z_[oZ+K] = T
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    _r2 = range(1, N + 1)
    for K in _r2:
        L = IPVT_[oIPVT+K]
        T = Z_[oZ+L]
        Z_[oZ+L] = Z_[oZ+K]
        Z_[oZ+K] = T
        if K < N:
            caxpy(([N - K], 0), ([T], 0), (A_, oA+K+K*s1A+1), ([1], 0), (Z_, oZ+K+1), ([1], 0))
        if not CABS1(Z_[oZ+K]) <= 1.0:
            S = 1.0/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
    else: K = _r2.start + len(_r2)*_r2.step
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    for KB in range(1, N + 1):
        K = N + 1 - KB
        if not CABS1(Z_[oZ+K]) <= CABS1(A_[oA+K+K*s1A]):
            S = CABS1(A_[oA+K+K*s1A])/CABS1(Z_[oZ+K])
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
        if CABS1(A_[oA+K+K*s1A]) != 0.0:
            Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
        if CABS1(A_[oA+K+K*s1A]) == 0.0:
            Z_[oZ+K] = complex(1.0, 0.0)
        T = -Z_[oZ+K]
        caxpy(([K - 1], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    if ANORM != 0.0:
        RCOND_[oRCOND] = YNORM/ANORM
    if ANORM == 0.0:
        RCOND_[oRCOND] = 0.0
    return
