from .._rt import _idiv
from .caxpy import caxpy
from .cdotc import cdotc
from .chpfa import chpfa
from .csscal import csscal
from .scasum import scasum

def chpco(_AP, _N, _KPVT, _RCOND, _Z):
    """Factor a complex Hermitian matrix stored in packed form by elimination with symmetric pivoting and estimate the condition number of the matrix."""
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    AK = AKM1 = BK = BKM1 = DENOM = EK = T = ZDUM = ZDUM2 = complex(0.0, 0.0)
    ANORM = S = YNORM = 0.0
    I = IJ = IK = IKM1 = IKP1 = J = JM1 = J1 = K = KK = KM1K = KM1KM1 = 0
    KP = KPS = KS = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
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
    chpfa(_AP, _N, _KPVT, (INFO_, 0))
    EK = complex(1.0, 0.0)
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(0.0, 0.0)
    K = N
    IK = _idiv(N*(N - 1), 2)
    while True:
        if K != 0:
            KK = IK + K
            IKM1 = IK - (K - 1)
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            KP = abs(KPVT_[oKPVT+K])
            KPS = K + 1 - KS
            if KP != KPS:
                T = Z_[oZ+KPS]
                Z_[oZ+KPS] = Z_[oZ+KP]
                Z_[oZ+KP] = T
            if CABS1(Z_[oZ+K]) != 0.0:
                EK = CSIGN1(EK, Z_[oZ+K])
            Z_[oZ+K] = Z_[oZ+K] + EK
            caxpy(([K - KS], 0), (Z_, oZ+K), (AP_, oAP+IK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 1:
                if CABS1(Z_[oZ+K-1]) != 0.0:
                    EK = CSIGN1(EK, Z_[oZ+K-1])
                Z_[oZ+K-1] = Z_[oZ+K-1] + EK
                caxpy(([K - KS], 0), (Z_, oZ+K-1), (AP_, oAP+IKM1+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 2:
                if not CABS1(Z_[oZ+K]) <= CABS1(AP_[oAP+KK]):
                    S = CABS1(AP_[oAP+KK])/CABS1(Z_[oZ+K])
                    csscal(_N, ([S], 0), _Z, ([1], 0))
                    EK = complex(S, 0.0)*EK
                if CABS1(AP_[oAP+KK]) != 0.0:
                    Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
                if CABS1(AP_[oAP+KK]) == 0.0:
                    Z_[oZ+K] = complex(1.0, 0.0)
            else:
                KM1K = IK + K - 1
                KM1KM1 = IKM1 + K - 1
                AK = AP_[oAP+KK]/AP_[oAP+KM1K].conjugate()
                AKM1 = AP_[oAP+KM1KM1]/AP_[oAP+KM1K]
                BK = Z_[oZ+K]/AP_[oAP+KM1K].conjugate()
                BKM1 = Z_[oZ+K-1]/AP_[oAP+KM1K]
                DENOM = AK*AKM1 - 1.0
                Z_[oZ+K] = (AKM1*BK - BKM1)/DENOM
                Z_[oZ+K-1] = (AK*BKM1 - BK)/DENOM
            K = K - KS
            IK = IK - K
            if KS == 2:
                IK = IK - (K + 1)
            continue
        break
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    K = 1
    IK = 0
    while True:
        if not K > N:
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            if K != 1:
                Z_[oZ+K] = Z_[oZ+K] + cdotc(([K - 1], 0), (AP_, oAP+IK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                IKP1 = IK + K
                if KS == 2:
                    Z_[oZ+K+1] = Z_[oZ+K+1] + cdotc(([K - 1], 0), (AP_, oAP+IKP1+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                KP = abs(KPVT_[oKPVT+K])
                if KP != K:
                    T = Z_[oZ+K]
                    Z_[oZ+K] = Z_[oZ+KP]
                    Z_[oZ+KP] = T
            IK = IK + K
            if KS == 2:
                IK = IK + (K + 1)
            K = K + KS
            continue
        break
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    K = N
    IK = _idiv(N*(N - 1), 2)
    while True:
        if K != 0:
            KK = IK + K
            IKM1 = IK - (K - 1)
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            if K != KS:
                KP = abs(KPVT_[oKPVT+K])
                KPS = K + 1 - KS
                if KP != KPS:
                    T = Z_[oZ+KPS]
                    Z_[oZ+KPS] = Z_[oZ+KP]
                    Z_[oZ+KP] = T
                caxpy(([K - KS], 0), (Z_, oZ+K), (AP_, oAP+IK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                if KS == 2:
                    caxpy(([K - KS], 0), (Z_, oZ+K-1), (AP_, oAP+IKM1+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 2:
                if not CABS1(Z_[oZ+K]) <= CABS1(AP_[oAP+KK]):
                    S = CABS1(AP_[oAP+KK])/CABS1(Z_[oZ+K])
                    csscal(_N, ([S], 0), _Z, ([1], 0))
                    YNORM = S*YNORM
                if CABS1(AP_[oAP+KK]) != 0.0:
                    Z_[oZ+K] = Z_[oZ+K]/AP_[oAP+KK]
                if CABS1(AP_[oAP+KK]) == 0.0:
                    Z_[oZ+K] = complex(1.0, 0.0)
            else:
                KM1K = IK + K - 1
                KM1KM1 = IKM1 + K - 1
                AK = AP_[oAP+KK]/AP_[oAP+KM1K].conjugate()
                AKM1 = AP_[oAP+KM1KM1]/AP_[oAP+KM1K]
                BK = Z_[oZ+K]/AP_[oAP+KM1K].conjugate()
                BKM1 = Z_[oZ+K-1]/AP_[oAP+KM1K]
                DENOM = AK*AKM1 - 1.0
                Z_[oZ+K] = (AKM1*BK - BKM1)/DENOM
                Z_[oZ+K-1] = (AK*BKM1 - BK)/DENOM
            K = K - KS
            IK = IK - K
            if KS == 2:
                IK = IK - (K + 1)
            continue
        break
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    K = 1
    IK = 0
    while True:
        if K > N:
            S = 1.0/scasum(_N, _Z, ([1], 0))
            csscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
            if ANORM != 0.0:
                RCOND_[oRCOND] = YNORM/ANORM
            if ANORM == 0.0:
                RCOND_[oRCOND] = 0.0
            return
        KS = 1
        if KPVT_[oKPVT+K] < 0:
            KS = 2
        if K != 1:
            Z_[oZ+K] = Z_[oZ+K] + cdotc(([K - 1], 0), (AP_, oAP+IK+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            IKP1 = IK + K
            if KS == 2:
                Z_[oZ+K+1] = Z_[oZ+K+1] + cdotc(([K - 1], 0), (AP_, oAP+IKP1+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            KP = abs(KPVT_[oKPVT+K])
            if KP != K:
                T = Z_[oZ+K]
                Z_[oZ+K] = Z_[oZ+KP]
                Z_[oZ+KP] = T
        IK = IK + K
        if KS == 2:
            IK = IK + (K + 1)
        K = K + KS
        continue
