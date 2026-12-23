from .._rt import sqrt
from .caxpy import caxpy
from .cswap import cswap

def cchdc(_A, _LDA, _P, _WORK, _JPVT, _JOB, _INFO):
    """Compute the Cholesky decomposition of a positive definite matrix.  A pivoting option allows the user to estimate the condition number of a positive definite matrix or determine the rank of a positive semidefinite matrix."""
    LDA = _LDA[0][_LDA[1]]
    P = _P[0][_P[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    PU = PL = PLP1 = J = JP = JT = K = KB = KM1 = KP1 = L = MAXL = 0
    TEMP = complex(0.0, 0.0)
    MAXDIA = 0.0
    SWAPK = NEGK = False
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    JPVT_, oJPVT_ = _JPVT
    oJPVT = oJPVT_ - 1
    PL = 1
    PU = 0
    INFO_[oINFO] = P
    if JOB != 0:
        _r1 = range(1, P + 1)
        for K in _r1:
            SWAPK = JPVT_[oJPVT+K] > 0
            NEGK = JPVT_[oJPVT+K] < 0
            JPVT_[oJPVT+K] = K
            if NEGK:
                JPVT_[oJPVT+K] = -JPVT_[oJPVT+K]
            if SWAPK:
                if K != PL:
                    cswap(([PL - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+PL*s1A+1), ([1], 0))
                    TEMP = A_[oA+K+K*s1A]
                    A_[oA+K+K*s1A] = A_[oA+PL+PL*s1A]
                    A_[oA+PL+PL*s1A] = TEMP
                    A_[oA+PL+K*s1A] = A_[oA+PL+K*s1A].conjugate()
                    PLP1 = PL + 1
                    if not P < PLP1:
                        for J in range(PLP1, P + 1):
                            if not J >= K:
                                TEMP = A_[oA+PL+J*s1A].conjugate()
                                A_[oA+PL+J*s1A] = A_[oA+J+K*s1A].conjugate()
                                A_[oA+J+K*s1A] = TEMP
                            else:
                                if J == K:
                                    continue
                                TEMP = A_[oA+K+J*s1A]
                                A_[oA+K+J*s1A] = A_[oA+PL+J*s1A]
                                A_[oA+PL+J*s1A] = TEMP
                    JPVT_[oJPVT+K] = JPVT_[oJPVT+PL]
                    JPVT_[oJPVT+PL] = K
                PL = PL + 1
        else: K = _r1.start + len(_r1)*_r1.step
        PU = P
        if not P < PL:
            for KB in range(PL, P + 1):
                K = P - KB + PL
                if not JPVT_[oJPVT+K] >= 0:
                    JPVT_[oJPVT+K] = -JPVT_[oJPVT+K]
                    if PU != K:
                        cswap(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+PU*s1A+1), ([1], 0))
                        TEMP = A_[oA+K+K*s1A]
                        A_[oA+K+K*s1A] = A_[oA+PU+PU*s1A]
                        A_[oA+PU+PU*s1A] = TEMP
                        A_[oA+K+PU*s1A] = A_[oA+K+PU*s1A].conjugate()
                        KP1 = K + 1
                        if not P < KP1:
                            for J in range(KP1, P + 1):
                                if not J >= PU:
                                    TEMP = A_[oA+K+J*s1A].conjugate()
                                    A_[oA+K+J*s1A] = A_[oA+J+PU*s1A].conjugate()
                                    A_[oA+J+PU*s1A] = TEMP
                                else:
                                    if J == PU:
                                        continue
                                    TEMP = A_[oA+K+J*s1A]
                                    A_[oA+K+J*s1A] = A_[oA+PU+J*s1A]
                                    A_[oA+PU+J*s1A] = TEMP
                        JT = JPVT_[oJPVT+K]
                        JPVT_[oJPVT+K] = JPVT_[oJPVT+PU]
                        JPVT_[oJPVT+PU] = JT
                    PU = PU - 1
    _r2 = range(1, P + 1)
    for K in _r2:
        MAXDIA = A_[oA+K+K*s1A].real
        KP1 = K + 1
        MAXL = K
        if not (K < PL or K >= PU):
            for L in range(KP1, PU + 1):
                if not A_[oA+L+L*s1A].real <= MAXDIA:
                    MAXDIA = A_[oA+L+L*s1A].real
                    MAXL = L
        if not MAXDIA > 0.0:
            INFO_[oINFO] = K - 1
            return
        if K != MAXL:
            KM1 = K - 1
            cswap(([KM1], 0), (A_, oA+K*s1A+1), ([1], 0), (A_, oA+MAXL*s1A+1), ([1], 0))
            A_[oA+MAXL+MAXL*s1A] = A_[oA+K+K*s1A]
            A_[oA+K+K*s1A] = complex(MAXDIA, 0.0)
            JP = JPVT_[oJPVT+MAXL]
            JPVT_[oJPVT+MAXL] = JPVT_[oJPVT+K]
            JPVT_[oJPVT+K] = JP
            A_[oA+K+MAXL*s1A] = A_[oA+K+MAXL*s1A].conjugate()
        WORK_[oWORK+K] = complex(sqrt(A_[oA+K+K*s1A].real), 0.0)
        A_[oA+K+K*s1A] = WORK_[oWORK+K]
        if not P < KP1:
            for J in range(KP1, P + 1):
                if K != MAXL:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            if not J >= MAXL:
                                TEMP = A_[oA+K+J*s1A].conjugate()
                                A_[oA+K+J*s1A] = A_[oA+J+MAXL*s1A].conjugate()
                                A_[oA+J+MAXL*s1A] = TEMP
                            else:
                                if J == MAXL:
                                    _p3 = 230
                                    continue
                                TEMP = A_[oA+K+J*s1A]
                                A_[oA+K+J*s1A] = A_[oA+MAXL+J*s1A]
                                A_[oA+MAXL+J*s1A] = TEMP
                            _p3 = 230
                        if _p3 == 230:
                            pass
                        break
                A_[oA+K+J*s1A] = A_[oA+K+J*s1A]/WORK_[oWORK+K]
                WORK_[oWORK+J] = A_[oA+K+J*s1A].conjugate()
                TEMP = -A_[oA+K+J*s1A]
                caxpy(([J - K], 0), ([TEMP], 0), (WORK_, oWORK+KP1), ([1], 0), (A_, oA+KP1+J*s1A), ([1], 0))
    else: K = _r2.start + len(_r2)*_r2.step
    return
