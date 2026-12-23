from .._rt import _idiv
from .caxpy import caxpy
from .cswap import cswap
from .icamax import icamax

def chpfa(_AP, _N, _KPVT, _INFO):
    """Factor a complex Hermitian matrix stored in packed form by elimination with symmetric pivoting."""
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    AK = AKM1 = BK = BKM1 = DENOM = MULK = MULKM1 = T = ZDUM = complex(0.0, 0.0)
    ABSAKK = ALPHA = COLMAX = ROWMAX = 0.0
    IJ = IJJ = IK = IKM1 = IM = IMAX = IMAXP1 = IMIM = IMJ = IMK = J = JJ = 0
    JK = JKM1 = JMAX = JMIM = K = KK = KM1 = KM1K = KM1KM1 = KM2 = KSTEP = 0
    SWAP = False
    AP_, oAP_ = _AP
    oAP = oAP_ - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    _j = 0
    ALPHA = 0.6403882032022076
    INFO_[oINFO] = 0
    K = N
    IK = _idiv(N*(N - 1), 2)
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                if K == 0:
                    return
                if not K > 1:
                    KPVT_[oKPVT+1] = 1
                    if CABS1(AP_[oAP+1]) == 0.0:
                        INFO_[oINFO] = 1
                    return
                KM1 = K - 1
                KK = IK + K
                ABSAKK = CABS1(AP_[oAP+KK])
                IMAX = icamax(([K - 1], 0), (AP_, oAP+IK+1), ([1], 0))
                IMK = IK + IMAX
                COLMAX = CABS1(AP_[oAP+IMK])
                if not ABSAKK < ALPHA*COLMAX:
                    KSTEP = 1
                    SWAP = False
                else:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            ROWMAX = 0.0
                            IMAXP1 = IMAX + 1
                            IM = _idiv(IMAX*(IMAX - 1), 2)
                            IMJ = IM + 2*IMAX
                            _r3 = range(IMAXP1, K + 1)
                            for J in _r3:
                                ROWMAX = max(ROWMAX, CABS1(AP_[oAP+IMJ]))
                                IMJ = IMJ + J
                            else: J = _r3.start + len(_r3)*_r3.step
                            if IMAX != 1:
                                JMAX = icamax(([IMAX - 1], 0), (AP_, oAP+IM+1), ([1], 0))
                                JMIM = JMAX + IM
                                ROWMAX = max(ROWMAX, CABS1(AP_[oAP+JMIM]))
                            IMIM = IMAX + IM
                            if not CABS1(AP_[oAP+IMIM]) < ALPHA*ROWMAX:
                                KSTEP = 1
                                SWAP = True
                            else:
                                if not ABSAKK < ALPHA*COLMAX*(COLMAX/ROWMAX):
                                    KSTEP = 1
                                    SWAP = False
                                    _p2 = 80
                                    continue
                                KSTEP = 2
                                SWAP = IMAX != KM1
                            _p2 = 80
                        if _p2 == 80:
                            pass
                        break
                if max(ABSAKK, COLMAX) == 0.0:
                    KPVT_[oKPVT+K] = K
                    INFO_[oINFO] = K
                else:
                    if KSTEP != 2:
                        if SWAP:
                            cswap(([IMAX], 0), (AP_, oAP+IM+1), ([1], 0), (AP_, oAP+IK+1), ([1], 0))
                            IMJ = IK + IMAX
                            for JJ in range(IMAX, K + 1):
                                J = K + IMAX - JJ
                                JK = IK + J
                                T = AP_[oAP+JK].conjugate()
                                AP_[oAP+JK] = AP_[oAP+IMJ].conjugate()
                                AP_[oAP+IMJ] = T
                                IMJ = IMJ - (J - 1)
                        IJ = IK - (K - 1)
                        for JJ in range(1, KM1 + 1):
                            J = K - JJ
                            JK = IK + J
                            MULK = -(AP_[oAP+JK]/AP_[oAP+KK])
                            T = MULK.conjugate()
                            caxpy(([J], 0), ([T], 0), (AP_, oAP+IK+1), ([1], 0), (AP_, oAP+IJ+1), ([1], 0))
                            IJJ = IJ + J
                            AP_[oAP+IJJ] = complex(AP_[oAP+IJJ].real, 0.0)
                            AP_[oAP+JK] = MULK
                            IJ = IJ - (J - 1)
                        KPVT_[oKPVT+K] = K
                        if SWAP:
                            KPVT_[oKPVT+K] = IMAX
                        _p1 = 190
                        continue
                    KM1K = IK + K - 1
                    IKM1 = IK - (K - 1)
                    if SWAP:
                        cswap(([IMAX], 0), (AP_, oAP+IM+1), ([1], 0), (AP_, oAP+IKM1+1), ([1], 0))
                        IMJ = IKM1 + IMAX
                        for JJ in range(IMAX, KM1 + 1):
                            J = KM1 + IMAX - JJ
                            JKM1 = IKM1 + J
                            T = AP_[oAP+JKM1].conjugate()
                            AP_[oAP+JKM1] = AP_[oAP+IMJ].conjugate()
                            AP_[oAP+IMJ] = T
                            IMJ = IMJ - (J - 1)
                        T = AP_[oAP+KM1K]
                        AP_[oAP+KM1K] = AP_[oAP+IMK]
                        AP_[oAP+IMK] = T
                    KM2 = K - 2
                    if KM2 != 0:
                        AK = AP_[oAP+KK]/AP_[oAP+KM1K]
                        KM1KM1 = IKM1 + K - 1
                        AKM1 = AP_[oAP+KM1KM1]/AP_[oAP+KM1K].conjugate()
                        DENOM = 1.0 - AK*AKM1
                        IJ = IK - (K - 1) - (K - 2)
                        for JJ in range(1, KM2 + 1):
                            J = KM1 - JJ
                            JK = IK + J
                            BK = AP_[oAP+JK]/AP_[oAP+KM1K]
                            JKM1 = IKM1 + J
                            BKM1 = AP_[oAP+JKM1]/AP_[oAP+KM1K].conjugate()
                            MULK = (AKM1*BK - BKM1)/DENOM
                            MULKM1 = (AK*BKM1 - BK)/DENOM
                            T = MULK.conjugate()
                            caxpy(([J], 0), ([T], 0), (AP_, oAP+IK+1), ([1], 0), (AP_, oAP+IJ+1), ([1], 0))
                            T = MULKM1.conjugate()
                            caxpy(([J], 0), ([T], 0), (AP_, oAP+IKM1+1), ([1], 0), (AP_, oAP+IJ+1), ([1], 0))
                            AP_[oAP+JK] = MULK
                            AP_[oAP+JKM1] = MULKM1
                            IJJ = IJ + J
                            AP_[oAP+IJJ] = complex(AP_[oAP+IJJ].real, 0.0)
                            IJ = IJ - (J - 1)
                    KPVT_[oKPVT+K] = 1 - K
                    if SWAP:
                        KPVT_[oKPVT+K] = -IMAX
                    KPVT_[oKPVT+K-1] = KPVT_[oKPVT+K]
                _p1 = 190
            if _p1 == 190:
                IK = IK - (K - 1)
                if KSTEP == 2:
                    IK = IK - (K - 2)
                K = K - KSTEP
                _j = 10
                break
            break
        if _j:
            _j = 0; continue
        break
