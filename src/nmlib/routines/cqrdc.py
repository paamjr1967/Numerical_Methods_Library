from .._rt import csqrt
from .caxpy import caxpy
from .cdotc import cdotc
from .cscal import cscal
from .cswap import cswap
from .scnrm2 import scnrm2

def cqrdc(_X, _LDX, _N, _P, _QRAUX, _JPVT, _WORK, _JOB):
    """Use Householder transformations to compute the QR factorization of an N by P matrix.  Column pivoting is a users option."""
    LDX = _LDX[0][_LDX[1]]
    N = _N[0][_N[1]]
    P = _P[0][_P[1]]
    JOB = _JOB[0][_JOB[1]]
    J = JP = L = LP1 = LUP = MAXJ = PL = PU = JJ = 0
    MAXNRM = TT = 0.0
    NRMXL = T = ZDUM = ZDUM1 = ZDUM2 = complex(0.0, 0.0)
    NEGJ = SWAPJ = False
    X_, oX_ = _X
    s1X = LDX
    oX = oX_ - s1X - 1
    QRAUX_, oQRAUX_ = _QRAUX
    oQRAUX = oQRAUX_ - 1
    JPVT_, oJPVT_ = _JPVT
    oJPVT = oJPVT_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    def CSIGN(ZDUM1_f, ZDUM2_f): return abs(ZDUM1_f)*(ZDUM2_f/abs(ZDUM2_f))
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    PL = 1
    PU = 0
    if JOB != 0:
        _r1 = range(1, P + 1)
        for J in _r1:
            SWAPJ = JPVT_[oJPVT+J] > 0
            NEGJ = JPVT_[oJPVT+J] < 0
            JPVT_[oJPVT+J] = J
            if NEGJ:
                JPVT_[oJPVT+J] = -J
            if SWAPJ:
                if J != PL:
                    cswap(_N, (X_, oX+PL*s1X+1), ([1], 0), (X_, oX+J*s1X+1), ([1], 0))
                JPVT_[oJPVT+J] = JPVT_[oJPVT+PL]
                JPVT_[oJPVT+PL] = J
                PL = PL + 1
        else: J = _r1.start + len(_r1)*_r1.step
        PU = P
        for JJ in range(1, P + 1):
            J = P - JJ + 1
            if not JPVT_[oJPVT+J] >= 0:
                JPVT_[oJPVT+J] = -JPVT_[oJPVT+J]
                if J != PU:
                    cswap(_N, (X_, oX+PU*s1X+1), ([1], 0), (X_, oX+J*s1X+1), ([1], 0))
                    JP = JPVT_[oJPVT+PU]
                    JPVT_[oJPVT+PU] = JPVT_[oJPVT+J]
                    JPVT_[oJPVT+J] = JP
                PU = PU - 1
    if not PU < PL:
        _r2 = range(PL, PU + 1)
        for J in _r2:
            QRAUX_[oQRAUX+J] = complex(scnrm2(_N, (X_, oX+J*s1X+1), ([1], 0)), 0.0)
            WORK_[oWORK+J] = QRAUX_[oQRAUX+J]
        else: J = _r2.start + len(_r2)*_r2.step
    LUP = min(N, P)
    for L in range(1, LUP + 1):
        if not (L < PL or L >= PU):
            MAXNRM = 0.0
            MAXJ = L
            _r3 = range(L, PU + 1)
            for J in _r3:
                if not QRAUX_[oQRAUX+J].real <= MAXNRM:
                    MAXNRM = QRAUX_[oQRAUX+J].real
                    MAXJ = J
            else: J = _r3.start + len(_r3)*_r3.step
            if MAXJ != L:
                cswap(_N, (X_, oX+L*s1X+1), ([1], 0), (X_, oX+MAXJ*s1X+1), ([1], 0))
                QRAUX_[oQRAUX+MAXJ] = QRAUX_[oQRAUX+L]
                WORK_[oWORK+MAXJ] = WORK_[oWORK+L]
                JP = JPVT_[oJPVT+MAXJ]
                JPVT_[oJPVT+MAXJ] = JPVT_[oJPVT+L]
                JPVT_[oJPVT+L] = JP
        QRAUX_[oQRAUX+L] = complex(0.0, 0.0)
        if L != N:
            NRMXL = complex(scnrm2(([N - L + 1], 0), (X_, oX+L+L*s1X), ([1], 0)), 0.0)
            if CABS1(NRMXL) != 0.0:
                if CABS1(X_[oX+L+L*s1X]) != 0.0:
                    NRMXL = CSIGN(NRMXL, X_[oX+L+L*s1X])
                cscal(([N - L + 1], 0), ([complex(1.0, 0.0)/NRMXL], 0), (X_, oX+L+L*s1X), ([1], 0))
                X_[oX+L+L*s1X] = complex(1.0, 0.0) + X_[oX+L+L*s1X]
                LP1 = L + 1
                if not P < LP1:
                    _r4 = range(LP1, P + 1)
                    for J in _r4:
                        T = -(cdotc(([N - L + 1], 0), (X_, oX+L+L*s1X), ([1], 0), (X_, oX+L+J*s1X), ([1], 0))/X_[oX+L+L*s1X])
                        caxpy(([N - L + 1], 0), ([T], 0), (X_, oX+L+L*s1X), ([1], 0), (X_, oX+L+J*s1X), ([1], 0))
                        if not (J < PL or J > PU):
                            if CABS1(QRAUX_[oQRAUX+J]) == 0.0:
                                continue
                            TT = 1.0 - (abs(X_[oX+L+J*s1X])/QRAUX_[oQRAUX+J].real)**2
                            TT = max(TT, 0.0)
                            T = complex(TT, 0.0)
                            TT = 1.0 + 0.05*TT*(QRAUX_[oQRAUX+J].real/WORK_[oWORK+J].real)**2
                            if TT != 1.0:
                                QRAUX_[oQRAUX+J] = QRAUX_[oQRAUX+J]*csqrt(T)
                            else:
                                QRAUX_[oQRAUX+J] = complex(scnrm2(([N - L], 0), (X_, oX+L+J*s1X+1), ([1], 0)), 0.0)
                                WORK_[oWORK+J] = QRAUX_[oQRAUX+J]
                    else: J = _r4.start + len(_r4)*_r4.step
                QRAUX_[oQRAUX+L] = X_[oX+L+L*s1X]
                X_[oX+L+L*s1X] = -NRMXL
    return
