from .caxpy import caxpy
from .cdotc import cdotc

def chisl(_A, _LDA, _N, _KPVT, _B):
    """Solve the complex Hermitian system using factors obtained from CHIFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    AK = AKM1 = BK = BKM1 = DENOM = TEMP = complex(0.0, 0.0)
    K = KP = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    K = N
    while True:
        if K != 0:
            if not KPVT_[oKPVT+K] < 0:
                if K != 1:
                    KP = KPVT_[oKPVT+K]
                    if KP != K:
                        TEMP = B_[oB+K]
                        B_[oB+K] = B_[oB+KP]
                        B_[oB+KP] = TEMP
                    caxpy(([K - 1], 0), (B_, oB+K), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
                B_[oB+K] = B_[oB+K]/A_[oA+K+K*s1A]
                K = K - 1
            else:
                if K != 2:
                    KP = abs(KPVT_[oKPVT+K])
                    if KP != K - 1:
                        TEMP = B_[oB+K-1]
                        B_[oB+K-1] = B_[oB+KP]
                        B_[oB+KP] = TEMP
                    caxpy(([K - 2], 0), (B_, oB+K), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
                    caxpy(([K - 2], 0), (B_, oB+K-1), (A_, oA+(K - 1)*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
                AK = A_[oA+K+K*s1A]/A_[oA+K+K*s1A-1].conjugate()
                AKM1 = A_[oA+K+(K - 1)*s1A-1]/A_[oA+K+K*s1A-1]
                BK = B_[oB+K]/A_[oA+K+K*s1A-1].conjugate()
                BKM1 = B_[oB+K-1]/A_[oA+K+K*s1A-1]
                DENOM = AK*AKM1 - 1.0
                B_[oB+K] = (AKM1*BK - BKM1)/DENOM
                B_[oB+K-1] = (AK*BKM1 - BK)/DENOM
                K = K - 2
            continue
        break
    K = 1
    while True:
        if K > N:
            return
        if not KPVT_[oKPVT+K] < 0:
            if K != 1:
                B_[oB+K] = B_[oB+K] + cdotc(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
                KP = KPVT_[oKPVT+K]
                if KP != K:
                    TEMP = B_[oB+K]
                    B_[oB+K] = B_[oB+KP]
                    B_[oB+KP] = TEMP
            K = K + 1
        else:
            if K != 1:
                B_[oB+K] = B_[oB+K] + cdotc(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
                B_[oB+K+1] = B_[oB+K+1] + cdotc(([K - 1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0), (B_, oB+1), ([1], 0))
                KP = abs(KPVT_[oKPVT+K])
                if KP != K:
                    TEMP = B_[oB+K]
                    B_[oB+K] = B_[oB+KP]
                    B_[oB+KP] = TEMP
            K = K + 2
        continue
