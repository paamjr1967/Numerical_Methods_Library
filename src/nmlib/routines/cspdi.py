from .._rt import _idiv, _imod
from .caxpy import caxpy
from .ccopy import ccopy
from .cdotu import cdotu
from .cswap import cswap

def cspdi(_AP, _N, _KPVT, _DET, _WORK, _JOB):
    """Compute the determinant and inverse of a complex symmetric matrix stored in packed form using the factors from CSPFA."""
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    AK = AKKP1 = AKP1 = D = T = TEMP = ZDUM = complex(0.0, 0.0)
    TEN = 0.0
    IJ = IK = IKP1 = IKS = J = JB = JK = JKP1 = K = KK = KKP1 = KM1 = 0
    KS = KSJ = KSKP1 = KSTEP = 0
    NOINV = NODET = False
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    NOINV = _imod(JOB, 10) == 0
    NODET = _idiv(_imod(JOB, 100), 10) == 0
    if not NODET:
        DET_[oDET+1] = complex(1.0, 0.0)
        DET_[oDET+2] = complex(0.0, 0.0)
        TEN = 10.0
        T = complex(0.0, 0.0)
        IK = 0
        _r1 = range(1, N + 1)
        for K in _r1:
            KK = IK + K
            D = AP_[oAP+KK]
            if not KPVT_[oKPVT+K] > 0:
                if CABS1(T) == 0.0:
                    IKP1 = IK + K
                    KKP1 = IKP1 + K
                    T = AP_[oAP+KKP1]
                    D = D/T*AP_[oAP+KKP1+1] - T
                else:
                    D = T
                    T = complex(0.0, 0.0)
            if not NODET:
                DET_[oDET+1] = D*DET_[oDET+1]
                if CABS1(DET_[oDET+1]) != 0.0:
                    while True:
                        if not CABS1(DET_[oDET+1]) >= 1.0:
                            DET_[oDET+1] = complex(TEN, 0.0)*DET_[oDET+1]
                            DET_[oDET+2] = DET_[oDET+2] - complex(1.0, 0.0)
                            continue
                        break
                    while True:
                        if not CABS1(DET_[oDET+1]) < TEN:
                            DET_[oDET+1] = DET_[oDET+1]/complex(TEN, 0.0)
                            DET_[oDET+2] = DET_[oDET+2] + complex(1.0, 0.0)
                            continue
                        break
            IK = IK + K
        else: K = _r1.start + len(_r1)*_r1.step
    if NOINV:
        return
    K = 1
    IK = 0
    while True:
        if K > N:
            return
        KM1 = K - 1
        KK = IK + K
        IKP1 = IK + K
        if not KPVT_[oKPVT+K] < 0:
            AP_[oAP+KK] = complex(1.0, 0.0)/AP_[oAP+KK]
            if not KM1 < 1:
                ccopy(([KM1], 0), (AP_, oAP+IK+1), ([1], 0), _WORK, ([1], 0))
                IJ = 0
                _r2 = range(1, KM1 + 1)
                for J in _r2:
                    JK = IK + J
                    AP_[oAP+JK] = cdotu(([J], 0), (AP_, oAP+IJ+1), ([1], 0), _WORK, ([1], 0))
                    caxpy(([J - 1], 0), (WORK_, oWORK+J), (AP_, oAP+IJ+1), ([1], 0), (AP_, oAP+IK+1), ([1], 0))
                    IJ = IJ + J
                else: J = _r2.start + len(_r2)*_r2.step
                AP_[oAP+KK] = AP_[oAP+KK] + cdotu(([KM1], 0), _WORK, ([1], 0), (AP_, oAP+IK+1), ([1], 0))
            KSTEP = 1
        else:
            KKP1 = IKP1 + K
            T = AP_[oAP+KKP1]
            AK = AP_[oAP+KK]/T
            AKP1 = AP_[oAP+KKP1+1]/T
            AKKP1 = AP_[oAP+KKP1]/T
            D = T*(AK*AKP1 - complex(1.0, 0.0))
            AP_[oAP+KK] = AKP1/D
            AP_[oAP+KKP1+1] = AK/D
            AP_[oAP+KKP1] = -(AKKP1/D)
            if not KM1 < 1:
                ccopy(([KM1], 0), (AP_, oAP+IKP1+1), ([1], 0), _WORK, ([1], 0))
                IJ = 0
                _r3 = range(1, KM1 + 1)
                for J in _r3:
                    JKP1 = IKP1 + J
                    AP_[oAP+JKP1] = cdotu(([J], 0), (AP_, oAP+IJ+1), ([1], 0), _WORK, ([1], 0))
                    caxpy(([J - 1], 0), (WORK_, oWORK+J), (AP_, oAP+IJ+1), ([1], 0), (AP_, oAP+IKP1+1), ([1], 0))
                    IJ = IJ + J
                else: J = _r3.start + len(_r3)*_r3.step
                AP_[oAP+KKP1+1] = AP_[oAP+KKP1+1] + cdotu(([KM1], 0), _WORK, ([1], 0), (AP_, oAP+IKP1+1), ([1], 0))
                AP_[oAP+KKP1] = AP_[oAP+KKP1] + cdotu(([KM1], 0), (AP_, oAP+IK+1), ([1], 0), (AP_, oAP+IKP1+1), ([1], 0))
                ccopy(([KM1], 0), (AP_, oAP+IK+1), ([1], 0), _WORK, ([1], 0))
                IJ = 0
                _r4 = range(1, KM1 + 1)
                for J in _r4:
                    JK = IK + J
                    AP_[oAP+JK] = cdotu(([J], 0), (AP_, oAP+IJ+1), ([1], 0), _WORK, ([1], 0))
                    caxpy(([J - 1], 0), (WORK_, oWORK+J), (AP_, oAP+IJ+1), ([1], 0), (AP_, oAP+IK+1), ([1], 0))
                    IJ = IJ + J
                else: J = _r4.start + len(_r4)*_r4.step
                AP_[oAP+KK] = AP_[oAP+KK] + cdotu(([KM1], 0), _WORK, ([1], 0), (AP_, oAP+IK+1), ([1], 0))
            KSTEP = 2
        KS = abs(KPVT_[oKPVT+K])
        if KS != K:
            IKS = _idiv(KS*(KS - 1), 2)
            cswap(([KS], 0), (AP_, oAP+IKS+1), ([1], 0), (AP_, oAP+IK+1), ([1], 0))
            KSJ = IK + KS
            for JB in range(KS, K + 1):
                J = K + KS - JB
                JK = IK + J
                TEMP = AP_[oAP+JK]
                AP_[oAP+JK] = AP_[oAP+KSJ]
                AP_[oAP+KSJ] = TEMP
                KSJ = KSJ - (J - 1)
            if KSTEP != 1:
                KSKP1 = IKP1 + KS
                TEMP = AP_[oAP+KSKP1]
                AP_[oAP+KSKP1] = AP_[oAP+KKP1]
                AP_[oAP+KKP1] = TEMP
        IK = IK + K
        if KSTEP == 2:
            IK = IK + K + 1
        K = K + KSTEP
        continue
