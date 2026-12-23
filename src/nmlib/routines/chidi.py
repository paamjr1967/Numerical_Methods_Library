from .._rt import _idiv, _imod
from .caxpy import caxpy
from .ccopy import ccopy
from .cdotc import cdotc
from .cswap import cswap

def chidi(_A, _LDA, _N, _KPVT, _DET, _INERT, _WORK, _JOB):
    """Compute the determinant, inertia and inverse of a complex Hermitian matrix using the factors obtained from CHIFA."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    JOB = _JOB[0][_JOB[1]]
    AKKP1 = TEMP = complex(0.0, 0.0)
    TEN = D = T = AK = AKP1 = 0.0
    J = JB = K = KM1 = KS = KSTEP = 0
    NOINV = NODET = NOERT = False
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    DET_, oDET_ = _DET
    oDET = oDET_ - 1
    INERT_, oINERT_ = _INERT
    oINERT = oINERT_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    NOINV = _imod(JOB, 10) == 0
    NODET = _idiv(_imod(JOB, 100), 10) == 0
    NOERT = _idiv(_imod(JOB, 1000), 100) == 0
    if not (NODET and NOERT):
        if not NOERT:
            INERT_[oINERT+1] = 0
            INERT_[oINERT+2] = 0
            INERT_[oINERT+3] = 0
        if not NODET:
            DET_[oDET+1] = 1.0
            DET_[oDET+2] = 0.0
            TEN = 10.0
        T = 0.0
        _r1 = range(1, N + 1)
        for K in _r1:
            D = A_[oA+K+K*s1A].real
            if not KPVT_[oKPVT+K] > 0:
                if T == 0.0:
                    T = abs(A_[oA+K+(K + 1)*s1A])
                    D = D/T*A_[oA+K+(K + 1)*s1A+1].real - T
                else:
                    D = T
                    T = 0.0
            if not NOERT:
                if D > 0.0:
                    INERT_[oINERT+1] = INERT_[oINERT+1] + 1
                if D < 0.0:
                    INERT_[oINERT+2] = INERT_[oINERT+2] + 1
                if D == 0.0:
                    INERT_[oINERT+3] = INERT_[oINERT+3] + 1
            if not NODET:
                DET_[oDET+1] = D*DET_[oDET+1]
                if DET_[oDET+1] != 0.0:
                    while True:
                        if not abs(DET_[oDET+1]) >= 1.0:
                            DET_[oDET+1] = TEN*DET_[oDET+1]
                            DET_[oDET+2] = DET_[oDET+2] - 1.0
                            continue
                        break
                    while True:
                        if not abs(DET_[oDET+1]) < TEN:
                            DET_[oDET+1] = DET_[oDET+1]/TEN
                            DET_[oDET+2] = DET_[oDET+2] + 1.0
                            continue
                        break
        else: K = _r1.start + len(_r1)*_r1.step
    if NOINV:
        return
    K = 1
    while True:
        if K > N:
            return
        KM1 = K - 1
        if not KPVT_[oKPVT+K] < 0:
            A_[oA+K+K*s1A] = complex(1.0/A_[oA+K+K*s1A].real, 0.0)
            if not KM1 < 1:
                ccopy(([KM1], 0), (A_, oA+K*s1A+1), ([1], 0), _WORK, ([1], 0))
                _r2 = range(1, KM1 + 1)
                for J in _r2:
                    A_[oA+J+K*s1A] = cdotc(([J], 0), (A_, oA+J*s1A+1), ([1], 0), _WORK, ([1], 0))
                    caxpy(([J - 1], 0), (WORK_, oWORK+J), (A_, oA+J*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
                else: J = _r2.start + len(_r2)*_r2.step
                A_[oA+K+K*s1A] = A_[oA+K+K*s1A] + complex(cdotc(([KM1], 0), _WORK, ([1], 0), (A_, oA+K*s1A+1), ([1], 0)).real, 0.0)
            KSTEP = 1
        else:
            T = abs(A_[oA+K+(K + 1)*s1A])
            AK = A_[oA+K+K*s1A].real/T
            AKP1 = A_[oA+K+(K + 1)*s1A+1].real/T
            AKKP1 = A_[oA+K+(K + 1)*s1A]/T
            D = T*(AK*AKP1 - 1.0)
            A_[oA+K+K*s1A] = complex(AKP1/D, 0.0)
            A_[oA+K+(K + 1)*s1A+1] = complex(AK/D, 0.0)
            A_[oA+K+(K + 1)*s1A] = -(AKKP1/D)
            if not KM1 < 1:
                ccopy(([KM1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0), _WORK, ([1], 0))
                _r3 = range(1, KM1 + 1)
                for J in _r3:
                    A_[oA+J+(K + 1)*s1A] = cdotc(([J], 0), (A_, oA+J*s1A+1), ([1], 0), _WORK, ([1], 0))
                    caxpy(([J - 1], 0), (WORK_, oWORK+J), (A_, oA+J*s1A+1), ([1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0))
                else: J = _r3.start + len(_r3)*_r3.step
                A_[oA+K+(K + 1)*s1A+1] = A_[oA+K+(K + 1)*s1A+1] + complex(cdotc(([KM1], 0), _WORK, ([1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0)).real, 0.0)
                A_[oA+K+(K + 1)*s1A] = A_[oA+K+(K + 1)*s1A] + cdotc(([KM1], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0))
                ccopy(([KM1], 0), (A_, oA+K*s1A+1), ([1], 0), _WORK, ([1], 0))
                _r4 = range(1, KM1 + 1)
                for J in _r4:
                    A_[oA+J+K*s1A] = cdotc(([J], 0), (A_, oA+J*s1A+1), ([1], 0), _WORK, ([1], 0))
                    caxpy(([J - 1], 0), (WORK_, oWORK+J), (A_, oA+J*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
                else: J = _r4.start + len(_r4)*_r4.step
                A_[oA+K+K*s1A] = A_[oA+K+K*s1A] + complex(cdotc(([KM1], 0), _WORK, ([1], 0), (A_, oA+K*s1A+1), ([1], 0)).real, 0.0)
            KSTEP = 2
        KS = abs(KPVT_[oKPVT+K])
        if KS != K:
            cswap(([KS], 0), (A_, oA+KS*s1A+1), ([1], 0), (A_, oA+K*s1A+1), ([1], 0))
            for JB in range(KS, K + 1):
                J = K + KS - JB
                TEMP = A_[oA+J+K*s1A].conjugate()
                A_[oA+J+K*s1A] = A_[oA+KS+J*s1A].conjugate()
                A_[oA+KS+J*s1A] = TEMP
            if KSTEP != 1:
                TEMP = A_[oA+KS+(K + 1)*s1A]
                A_[oA+KS+(K + 1)*s1A] = A_[oA+K+(K + 1)*s1A]
                A_[oA+K+(K + 1)*s1A] = TEMP
        K = K + KSTEP
        continue
