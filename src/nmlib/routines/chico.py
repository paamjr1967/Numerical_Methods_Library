from .caxpy import caxpy
from .cdotc import cdotc
from .chifa import chifa
from .csscal import csscal
from .scasum import scasum

def chico(_A, _LDA, _N, _KPVT, _RCOND, _Z):
    """Factor a complex Hermitian matrix by elimination with sym- metric pivoting and estimate the condition of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    AK = AKM1 = BK = BKM1 = DENOM = EK = T = ZDUM = ZDUM2 = complex(0.0, 0.0)
    ANORM = S = YNORM = 0.0
    I = J = JM1 = K = KP = KPS = KS = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    def CSIGN1(ZDUM_f, ZDUM2_f): return CABS1(ZDUM_f)*(ZDUM2_f/CABS1(ZDUM2_f))
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(scasum(([J], 0), (A_, oA+J*s1A+1), ([1], 0)), 0.0)
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                Z_[oZ+I] = complex(Z_[oZ+I].real + CABS1(A_[oA+I+J*s1A]), 0.0)
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J].real)
    chifa(_A, _LDA, _N, _KPVT, (INFO_, 0))
    EK = complex(1.0, 0.0)
    for J in range(1, N + 1):
        Z_[oZ+J] = complex(0.0, 0.0)
    K = N
    while True:
        if K != 0:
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
            caxpy(([K - KS], 0), (Z_, oZ+K), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 1:
                if CABS1(Z_[oZ+K-1]) != 0.0:
                    EK = CSIGN1(EK, Z_[oZ+K-1])
                Z_[oZ+K-1] = Z_[oZ+K-1] + EK
                caxpy(([K - KS], 0), (Z_, oZ+K-1), (A_, oA+(K - 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 2:
                if not CABS1(Z_[oZ+K]) <= CABS1(A_[oA+K+K*s1A]):
                    S = CABS1(A_[oA+K+K*s1A])/CABS1(Z_[oZ+K])
                    csscal(_N, ([S], 0), _Z, ([1], 0))
                    EK = complex(S, 0.0)*EK
                if CABS1(A_[oA+K+K*s1A]) != 0.0:
                    Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
                if CABS1(A_[oA+K+K*s1A]) == 0.0:
                    Z_[oZ+K] = complex(1.0, 0.0)
            else:
                AK = A_[oA+K+K*s1A]/A_[oA+K+K*s1A-1].conjugate()
                AKM1 = A_[oA+K+(K - 1)*s1A-1]/A_[oA+K+K*s1A-1]
                BK = Z_[oZ+K]/A_[oA+K+K*s1A-1].conjugate()
                BKM1 = Z_[oZ+K-1]/A_[oA+K+K*s1A-1]
                DENOM = AK*AKM1 - 1.0
                Z_[oZ+K] = (AKM1*BK - BKM1)/DENOM
                Z_[oZ+K-1] = (AK*BKM1 - BK)/DENOM
            K = K - KS
            continue
        break
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    K = 1
    while True:
        if not K > N:
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            if K != 1:
                Z_[oZ+K] = Z_[oZ+K] + cdotc(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                if KS == 2:
                    Z_[oZ+K+1] = Z_[oZ+K+1] + cdotc(([K - 1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                KP = abs(KPVT_[oKPVT+K])
                if KP != K:
                    T = Z_[oZ+K]
                    Z_[oZ+K] = Z_[oZ+KP]
                    Z_[oZ+KP] = T
            K = K + KS
            continue
        break
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    K = N
    while True:
        if K != 0:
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
                caxpy(([K - KS], 0), (Z_, oZ+K), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                if KS == 2:
                    caxpy(([K - KS], 0), (Z_, oZ+K-1), (A_, oA+(K - 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 2:
                if not CABS1(Z_[oZ+K]) <= CABS1(A_[oA+K+K*s1A]):
                    S = CABS1(A_[oA+K+K*s1A])/CABS1(Z_[oZ+K])
                    csscal(_N, ([S], 0), _Z, ([1], 0))
                    YNORM = S*YNORM
                if CABS1(A_[oA+K+K*s1A]) != 0.0:
                    Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
                if CABS1(A_[oA+K+K*s1A]) == 0.0:
                    Z_[oZ+K] = complex(1.0, 0.0)
            else:
                AK = A_[oA+K+K*s1A]/A_[oA+K+K*s1A-1].conjugate()
                AKM1 = A_[oA+K+(K - 1)*s1A-1]/A_[oA+K+K*s1A-1]
                BK = Z_[oZ+K]/A_[oA+K+K*s1A-1].conjugate()
                BKM1 = Z_[oZ+K-1]/A_[oA+K+K*s1A-1]
                DENOM = AK*AKM1 - 1.0
                Z_[oZ+K] = (AKM1*BK - BKM1)/DENOM
                Z_[oZ+K-1] = (AK*BKM1 - BK)/DENOM
            K = K - KS
            continue
        break
    S = 1.0/scasum(_N, _Z, ([1], 0))
    csscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    K = 1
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
            Z_[oZ+K] = Z_[oZ+K] + cdotc(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS == 2:
                Z_[oZ+K+1] = Z_[oZ+K+1] + cdotc(([K - 1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            KP = abs(KPVT_[oKPVT+K])
            if KP != K:
                T = Z_[oZ+K]
                Z_[oZ+K] = Z_[oZ+KP]
                Z_[oZ+KP] = T
        K = K + KS
        continue
