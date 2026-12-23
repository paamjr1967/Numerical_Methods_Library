from .._rt import _idiv
from .caxpy import caxpy
from .cdotc import cdotc

def chpsl(_AP, _N, _KPVT, _B):
    """Solve a complex Hermitian system using factors obtained from CHPFA."""
    N = _N[0][_N[1]]
    AK = AKM1 = BK = BKM1 = DENOM = TEMP = complex(0.0, 0.0)
    IK = IKM1 = IKP1 = K = KK = KM1K = KM1KM1 = KP = 0
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    K = N
    IK = _idiv(N*(N - 1), 2)
    while True:
        if K != 0:
            KK = IK + K
            if not KPVT_[oKPVT+K] < 0:
                if K != 1:
                    KP = KPVT_[oKPVT+K]
                    if KP != K:
                        TEMP = B_[oB+K]
                        B_[oB+K] = B_[oB+KP]
                        B_[oB+KP] = TEMP
                    caxpy(([K - 1], 0), (B_, oB+K), (AP_, oAP+IK+1), ([1], 0), (B_, oB+1), ([1], 0))
                B_[oB+K] = B_[oB+K]/AP_[oAP+KK]
                K = K - 1
                IK = IK - K
            else:
                IKM1 = IK - (K - 1)
                if K != 2:
                    KP = abs(KPVT_[oKPVT+K])
                    if KP != K - 1:
                        TEMP = B_[oB+K-1]
                        B_[oB+K-1] = B_[oB+KP]
                        B_[oB+KP] = TEMP
                    caxpy(([K - 2], 0), (B_, oB+K), (AP_, oAP+IK+1), ([1], 0), (B_, oB+1), ([1], 0))
                    caxpy(([K - 2], 0), (B_, oB+K-1), (AP_, oAP+IKM1+1), ([1], 0), (B_, oB+1), ([1], 0))
                KM1K = IK + K - 1
                KK = IK + K
                AK = AP_[oAP+KK]/AP_[oAP+KM1K].conjugate()
                KM1KM1 = IKM1 + K - 1
                AKM1 = AP_[oAP+KM1KM1]/AP_[oAP+KM1K]
                BK = B_[oB+K]/AP_[oAP+KM1K].conjugate()
                BKM1 = B_[oB+K-1]/AP_[oAP+KM1K]
                DENOM = AK*AKM1 - 1.0
                B_[oB+K] = (AKM1*BK - BKM1)/DENOM
                B_[oB+K-1] = (AK*BKM1 - BK)/DENOM
                K = K - 2
                IK = IK - (K + 1) - K
            continue
        break
    K = 1
    IK = 0
    while True:
        if K > N:
            return
        if not KPVT_[oKPVT+K] < 0:
            if K != 1:
                B_[oB+K] = B_[oB+K] + cdotc(([K - 1], 0), (AP_, oAP+IK+1), ([1], 0), (B_, oB+1), ([1], 0))
                KP = KPVT_[oKPVT+K]
                if KP != K:
                    TEMP = B_[oB+K]
                    B_[oB+K] = B_[oB+KP]
                    B_[oB+KP] = TEMP
            IK = IK + K
            K = K + 1
        else:
            if K != 1:
                B_[oB+K] = B_[oB+K] + cdotc(([K - 1], 0), (AP_, oAP+IK+1), ([1], 0), (B_, oB+1), ([1], 0))
                IKP1 = IK + K
                B_[oB+K+1] = B_[oB+K+1] + cdotc(([K - 1], 0), (AP_, oAP+IKP1+1), ([1], 0), (B_, oB+1), ([1], 0))
                KP = abs(KPVT_[oKPVT+K])
                if KP != K:
                    TEMP = B_[oB+K]
                    B_[oB+K] = B_[oB+KP]
                    B_[oB+KP] = TEMP
            IK = IK + K + K + 1
            K = K + 2
        continue
