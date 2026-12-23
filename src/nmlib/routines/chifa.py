from .caxpy import caxpy
from .cswap import cswap
from .icamax import icamax

def chifa(_A, _LDA, _N, _KPVT, _INFO):
    """Factor a complex Hermitian matrix by elimination (symmetric pivoting)."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    INFO_, oINFO = _INFO
    AK = AKM1 = BK = BKM1 = DENOM = MULK = MULKM1 = T = ZDUM = complex(0.0, 0.0)
    ABSAKK = ALPHA = COLMAX = ROWMAX = 0.0
    IMAX = IMAXP1 = J = JJ = JMAX = K = KM1 = KM2 = KSTEP = 0
    SWAP = False
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    _j = 0
    ALPHA = 0.6403882032022076
    INFO_[oINFO] = 0
    K = N
    while True:
        _p1 = 0
        while True:
            if _p1 == 0:
                if K == 0:
                    return
                if not K > 1:
                    KPVT_[oKPVT+1] = 1
                    if CABS1(A_[oA+s1A+1]) == 0.0:
                        INFO_[oINFO] = 1
                    return
                KM1 = K - 1
                ABSAKK = CABS1(A_[oA+K+K*s1A])
                IMAX = icamax(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0))
                COLMAX = CABS1(A_[oA+IMAX+K*s1A])
                if not ABSAKK < ALPHA*COLMAX:
                    KSTEP = 1
                    SWAP = False
                else:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            ROWMAX = 0.0
                            IMAXP1 = IMAX + 1
                            _r3 = range(IMAXP1, K + 1)
                            for J in _r3:
                                ROWMAX = max(ROWMAX, CABS1(A_[oA+IMAX+J*s1A]))
                            else: J = _r3.start + len(_r3)*_r3.step
                            if IMAX != 1:
                                JMAX = icamax(([IMAX - 1], 0), (A_, oA+IMAX*s1A+1), ([1], 0))
                                ROWMAX = max(ROWMAX, CABS1(A_[oA+JMAX+IMAX*s1A]))
                            if not CABS1(A_[oA+IMAX+IMAX*s1A]) < ALPHA*ROWMAX:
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
                            cswap(([IMAX], 0), (A_, oA+IMAX*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
                            for JJ in range(IMAX, K + 1):
                                J = K + IMAX - JJ
                                T = A_[oA+J+K*s1A].conjugate()
                                A_[oA+J+K*s1A] = A_[oA+IMAX+J*s1A].conjugate()
                                A_[oA+IMAX+J*s1A] = T
                        for JJ in range(1, KM1 + 1):
                            J = K - JJ
                            MULK = -(A_[oA+J+K*s1A]/A_[oA+K+K*s1A])
                            T = MULK.conjugate()
                            caxpy(([J], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
                            A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real, 0.0)
                            A_[oA+J+K*s1A] = MULK
                        KPVT_[oKPVT+K] = K
                        if SWAP:
                            KPVT_[oKPVT+K] = IMAX
                        _p1 = 190
                        continue
                    if SWAP:
                        cswap(([IMAX], 0), (A_, oA+IMAX*s1A+1), ([1], 0), (A_, oA+(K - 1)*s1A+1), ([1], 0))
                        for JJ in range(IMAX, KM1 + 1):
                            J = KM1 + IMAX - JJ
                            T = A_[oA+J+(K - 1)*s1A].conjugate()
                            A_[oA+J+(K - 1)*s1A] = A_[oA+IMAX+J*s1A].conjugate()
                            A_[oA+IMAX+J*s1A] = T
                        T = A_[oA+K+K*s1A-1]
                        A_[oA+K+K*s1A-1] = A_[oA+IMAX+K*s1A]
                        A_[oA+IMAX+K*s1A] = T
                    KM2 = K - 2
                    if KM2 != 0:
                        AK = A_[oA+K+K*s1A]/A_[oA+K+K*s1A-1]
                        AKM1 = A_[oA+K+(K - 1)*s1A-1]/A_[oA+K+K*s1A-1].conjugate()
                        DENOM = 1.0 - AK*AKM1
                        for JJ in range(1, KM2 + 1):
                            J = KM1 - JJ
                            BK = A_[oA+J+K*s1A]/A_[oA+K+K*s1A-1]
                            BKM1 = A_[oA+J+(K - 1)*s1A]/A_[oA+K+K*s1A-1].conjugate()
                            MULK = (AKM1*BK - BKM1)/DENOM
                            MULKM1 = (AK*BKM1 - BK)/DENOM
                            T = MULK.conjugate()
                            caxpy(([J], 0), ([T], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
                            T = MULKM1.conjugate()
                            caxpy(([J], 0), ([T], 0), (A_, oA+(K - 1)*s1A+1), ([1], 0), (A_, oA+J*s1A+1), ([1], 0))
                            A_[oA+J+K*s1A] = MULK
                            A_[oA+J+(K - 1)*s1A] = MULKM1
                            A_[oA+J+J*s1A] = complex(A_[oA+J+J*s1A].real, 0.0)
                    KPVT_[oKPVT+K] = 1 - K
                    if SWAP:
                        KPVT_[oKPVT+K] = -IMAX
                    KPVT_[oKPVT+K-1] = KPVT_[oKPVT+K]
                _p1 = 190
            if _p1 == 190:
                K = K - KSTEP
                _j = 10
                break
            break
        if _j:
            _j = 0; continue
        break
