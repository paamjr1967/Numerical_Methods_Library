from .._rt import _idiv, _imod
from .d1mach import d1mach
from .d1mpyq import d1mpyq
from .d1updt import d1updt
from .ddoglg import ddoglg
from .denorm import denorm
from .dfdjc1 import dfdjc1
from .dqform import dqform
from .dqrfac import dqrfac
from .xermsg import xermsg

ONE = 1.0
P0001 = 0.0001
P001 = 0.001
P1 = 0.1
P5 = 0.5
ZERO = 0.0

def dnsq(_FCN, _JAC, _IOPT, _N, _X, _FVEC, _FJAC, _LDFJAC, _XTOL, _MAXFEV, _ML, _MU, _EPSFCN, _DIAG, _MODE, _FACTOR, _NPRINT, _INFO, _NFEV, _NJEV, _R, _LR, _QTF, _WA1, _WA2, _WA3, _WA4):
    """Find a zero of a system of a N nonlinear functions in N variables by a modification of the Powell hybrid method."""
    IOPT = _IOPT[0][_IOPT[1]]
    N_, oN = _N
    LDFJAC_, oLDFJAC = _LDFJAC
    XTOL = _XTOL[0][_XTOL[1]]
    MAXFEV = _MAXFEV[0][_MAXFEV[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    EPSFCN = _EPSFCN[0][_EPSFCN[1]]
    MODE = _MODE[0][_MODE[1]]
    FACTOR = _FACTOR[0][_FACTOR[1]]
    NPRINT = _NPRINT[0][_NPRINT[1]]
    INFO_, oINFO = _INFO
    NFEV_, oNFEV = _NFEV
    NJEV_, oNJEV = _NJEV
    LR = _LR[0][_LR[1]]
    IFLAG_ = [0]
    SING_ = [False]
    I = ITER = J = JM1 = L = NCFAIL = NCSUC = NSLOW1 = NSLOW2 = 0
    ACTRED = DELTA = EPSMCH = FNORM = FNORM1 = PNORM = PRERED = RATIO = SUM = TEMP = XNORM = 0.0
    JEVAL = False
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJAC_, oFJAC_ = _FJAC
    s1FJAC = LDFJAC_[oLDFJAC]
    oFJAC = oFJAC_ - s1FJAC - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    QTF_, oQTF_ = _QTF
    oQTF = oQTF_ - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    WA3_, oWA3_ = _WA3
    oWA3 = oWA3_ - 1
    WA4_, oWA4_ = _WA4
    oWA4 = oWA4_ - 1
    IWA = [0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            EPSMCH = d1mach(([4], 0))
            INFO_[oINFO] = 0
            IFLAG_[0] = 0
            NFEV_[oNFEV] = 0
            NJEV_[oNJEV] = 0
            if not (IOPT < 1 or IOPT > 2 or N_[oN] <= 0 or XTOL < ZERO or MAXFEV <= 0 or ML < 0 or MU < 0 or FACTOR <= ZERO or LDFJAC_[oLDFJAC] < N_[oN] or LR < _idiv(N_[oN]*(N_[oN] + 1), 2)):
                if MODE == 2:
                    for J in range(1, N_[oN] + 1):
                        if DIAG_[oDIAG+J] <= ZERO:
                            _p1 = 320
                            _j = 320
                            break
                    if _j:
                        _j = 0; continue
                IFLAG_[0] = 1
                _FCN(_N, _X, _FVEC, (IFLAG_, 0))
                NFEV_[oNFEV] = 1
                if IFLAG_[0] < 0:
                    _p1 = 320
                    continue
                FNORM = denorm(_N, _FVEC)
                ITER = 1
                NCSUC = 0
                NCFAIL = 0
                NSLOW1 = 0
                NSLOW2 = 0
                while True:
                    JEVAL = True
                    if IOPT != 2:
                        _JAC(_N, _X, _FVEC, _FJAC, _LDFJAC, (IFLAG_, 0))
                        NJEV_[oNJEV] = NJEV_[oNJEV] + 1
                    else:
                        IFLAG_[0] = 2
                        dfdjc1(_FCN, _N, _X, _FVEC, _FJAC, _LDFJAC, (IFLAG_, 0), _ML, _MU, _EPSFCN, _WA1, _WA2)
                        NFEV_[oNFEV] = NFEV_[oNFEV] + min(ML + MU + 1, N_[oN])
                    if IFLAG_[0] < 0:
                        _p1 = 320
                        _j = 320
                        break
                    dqrfac(_N, _N, _FJAC, _LDFJAC, ([False], 0), (IWA, 0), ([1], 0), _WA1, _WA2, _WA3)
                    if ITER == 1:
                        if MODE != 2:
                            for J in range(1, N_[oN] + 1):
                                DIAG_[oDIAG+J] = WA2_[oWA2+J]
                                if WA2_[oWA2+J] == ZERO:
                                    DIAG_[oDIAG+J] = ONE
                        for J in range(1, N_[oN] + 1):
                            WA3_[oWA3+J] = DIAG_[oDIAG+J]*X_[oX+J]
                        XNORM = denorm(_N, _WA3)
                        DELTA = FACTOR*XNORM
                        if DELTA == ZERO:
                            DELTA = FACTOR
                    for I in range(1, N_[oN] + 1):
                        QTF_[oQTF+I] = FVEC_[oFVEC+I]
                    for J in range(1, N_[oN] + 1):
                        if FJAC_[oFJAC+J+J*s1FJAC] != ZERO:
                            SUM = ZERO
                            for I in range(J, N_[oN] + 1):
                                SUM = SUM + FJAC_[oFJAC+I+J*s1FJAC]*QTF_[oQTF+I]
                            TEMP = -(SUM/FJAC_[oFJAC+J+J*s1FJAC])
                            for I in range(J, N_[oN] + 1):
                                QTF_[oQTF+I] = QTF_[oQTF+I] + FJAC_[oFJAC+I+J*s1FJAC]*TEMP
                    SING_[0] = False
                    for J in range(1, N_[oN] + 1):
                        L = J
                        JM1 = J - 1
                        if not JM1 < 1:
                            for I in range(1, JM1 + 1):
                                R_[oR+L] = FJAC_[oFJAC+I+J*s1FJAC]
                                L = L + N_[oN] - I
                        R_[oR+L] = WA1_[oWA1+J]
                        if WA1_[oWA1+J] == ZERO:
                            SING_[0] = True
                    dqform(_N, _N, _FJAC, _LDFJAC, _WA1)
                    if MODE != 2:
                        for J in range(1, N_[oN] + 1):
                            DIAG_[oDIAG+J] = max(DIAG_[oDIAG+J], WA2_[oWA2+J])
                    while True:
                        if not NPRINT <= 0:
                            IFLAG_[0] = 0
                            if _imod(ITER - 1, NPRINT) == 0:
                                _FCN(_N, _X, _FVEC, (IFLAG_, 0))
                            if IFLAG_[0] < 0:
                                _p1 = 320
                                _j = 320
                                break
                        ddoglg(_N, _R, _LR, _DIAG, _QTF, ([DELTA], 0), _WA1, _WA2, _WA3)
                        for J in range(1, N_[oN] + 1):
                            WA1_[oWA1+J] = -WA1_[oWA1+J]
                            WA2_[oWA2+J] = X_[oX+J] + WA1_[oWA1+J]
                            WA3_[oWA3+J] = DIAG_[oDIAG+J]*WA1_[oWA1+J]
                        PNORM = denorm(_N, _WA3)
                        if ITER == 1:
                            DELTA = min(DELTA, PNORM)
                        IFLAG_[0] = 1
                        _FCN(_N, _WA2, _WA4, (IFLAG_, 0))
                        NFEV_[oNFEV] = NFEV_[oNFEV] + 1
                        if IFLAG_[0] < 0:
                            _p1 = 320
                            _j = 320
                            break
                        FNORM1 = denorm(_N, _WA4)
                        ACTRED = -ONE
                        if FNORM1 < FNORM:
                            ACTRED = ONE - (FNORM1/FNORM)**2
                        L = 1
                        for I in range(1, N_[oN] + 1):
                            SUM = ZERO
                            for J in range(I, N_[oN] + 1):
                                SUM = SUM + R_[oR+L]*WA1_[oWA1+J]
                                L = L + 1
                            WA3_[oWA3+I] = QTF_[oQTF+I] + SUM
                        TEMP = denorm(_N, _WA3)
                        PRERED = ZERO
                        if TEMP < FNORM:
                            PRERED = ONE - (TEMP/FNORM)**2
                        RATIO = ZERO
                        if PRERED > ZERO:
                            RATIO = ACTRED/PRERED
                        if not RATIO >= P1:
                            NCSUC = 0
                            NCFAIL = NCFAIL + 1
                            DELTA = P5*DELTA
                        else:
                            NCFAIL = 0
                            NCSUC = NCSUC + 1
                            if RATIO >= P5 or NCSUC > 1:
                                DELTA = max(DELTA, PNORM/P5)
                            if abs(RATIO - ONE) <= P1:
                                DELTA = PNORM/P5
                        if not RATIO < P0001:
                            for J in range(1, N_[oN] + 1):
                                X_[oX+J] = WA2_[oWA2+J]
                                WA2_[oWA2+J] = DIAG_[oDIAG+J]*X_[oX+J]
                                FVEC_[oFVEC+J] = WA4_[oWA4+J]
                            XNORM = denorm(_N, _WA2)
                            FNORM = FNORM1
                            ITER = ITER + 1
                        NSLOW1 = NSLOW1 + 1
                        if ACTRED >= P001:
                            NSLOW1 = 0
                        if JEVAL:
                            NSLOW2 = NSLOW2 + 1
                        if ACTRED >= P1:
                            NSLOW2 = 0
                        if DELTA <= XTOL*XNORM or FNORM == ZERO:
                            INFO_[oINFO] = 1
                        if INFO_[oINFO] != 0:
                            _p1 = 320
                            _j = 320
                            break
                        if NFEV_[oNFEV] >= MAXFEV:
                            INFO_[oINFO] = 2
                        if P1*max(P1*DELTA, PNORM) <= EPSMCH*XNORM:
                            INFO_[oINFO] = 3
                        if NSLOW2 == 5:
                            INFO_[oINFO] = 4
                        if NSLOW1 == 10:
                            INFO_[oINFO] = 5
                        if INFO_[oINFO] != 0:
                            _p1 = 320
                            _j = 320
                            break
                        if NCFAIL != 2:
                            for J in range(1, N_[oN] + 1):
                                SUM = ZERO
                                for I in range(1, N_[oN] + 1):
                                    SUM = SUM + FJAC_[oFJAC+I+J*s1FJAC]*WA4_[oWA4+I]
                                WA2_[oWA2+J] = (SUM - WA3_[oWA3+J])/PNORM
                                WA1_[oWA1+J] = DIAG_[oDIAG+J]*(DIAG_[oDIAG+J]*WA1_[oWA1+J]/PNORM)
                                if RATIO >= P0001:
                                    QTF_[oQTF+J] = SUM
                            d1updt(_N, _N, _R, _LR, _WA1, _WA2, _WA3, (SING_, 0))
                            d1mpyq(_N, _N, _FJAC, _LDFJAC, _WA2, _WA3)
                            d1mpyq(([1], 0), _N, _QTF, ([1], 0), _WA2, _WA3)
                            JEVAL = False
                            continue
                        break
                    if _j: break
                    continue
                if _j:
                    _j = 0; continue
            _p1 = 320
        if _p1 == 320:
            if IFLAG_[0] < 0:
                INFO_[oINFO] = IFLAG_[0]
            IFLAG_[0] = 0
            if NPRINT > 0:
                _FCN(_N, _X, _FVEC, (IFLAG_, 0))
            if INFO_[oINFO] < 0:
                xermsg((['SLATEC'], 0), (['DNSQ'], 0), (['EXECUTION TERMINATED BECAUSE USER SET IFLAG NEGATIVE.'], 0), ([1], 0), ([1], 0))
            if INFO_[oINFO] == 0:
                xermsg((['SLATEC'], 0), (['DNSQ'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
            if INFO_[oINFO] == 2:
                xermsg((['SLATEC'], 0), (['DNSQ'], 0), (['TOO MANY FUNCTION EVALUATIONS.'], 0), ([9], 0), ([1], 0))
            if INFO_[oINFO] == 3:
                xermsg((['SLATEC'], 0), (['DNSQ'], 0), (['XTOL TOO SMALL. NO FURTHER IMPROVEMENT POSSIBLE.'], 0), ([3], 0), ([1], 0))
            if INFO_[oINFO] > 4:
                xermsg((['SLATEC'], 0), (['DNSQ'], 0), (['ITERATION NOT MAKING GOOD PROGRESS.'], 0), ([1], 0), ([1], 0))
            return
        break
