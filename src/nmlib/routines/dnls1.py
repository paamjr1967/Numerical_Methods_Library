from .._rt import _imod, _io, _pad, sqrt
from .d1mach import d1mach
from .dckder import dckder
from .denorm import denorm
from .dfdjc3 import dfdjc3
from .dmpar import dmpar
from .dqrfac import dqrfac
from .dwupdt import dwupdt
from .xermsg import xermsg

ONE = 1.0
P1 = 0.1
P5 = 0.5
P25 = 0.25
P75 = 0.75
P0001 = 0.0001
ZERO = 0.0
CHKLIM = 0.1

def dnls1(_FCN, _IOPT, _M, _N, _X, _FVEC, _FJAC, _LDFJAC, _FTOL, _XTOL, _GTOL, _MAXFEV, _EPSFCN, _DIAG, _MODE, _FACTOR, _NPRINT, _INFO, _NFEV, _NJEV, _IPVT, _QTF, _WA1, _WA2, _WA3, _WA4):
    """Minimize the sum of the squares of M nonlinear functions in N variables by a modification of the Levenberg-Marquardt algorithm."""
    IOPT = _IOPT[0][_IOPT[1]]
    M_, oM = _M
    N_, oN = _N
    LDFJAC_, oLDFJAC = _LDFJAC
    FTOL = _FTOL[0][_FTOL[1]]
    XTOL = _XTOL[0][_XTOL[1]]
    GTOL = _GTOL[0][_GTOL[1]]
    MAXFEV = _MAXFEV[0][_MAXFEV[1]]
    EPSFCN = _EPSFCN[0][_EPSFCN[1]]
    MODE = _MODE[0][_MODE[1]]
    FACTOR = _FACTOR[0][_FACTOR[1]]
    NPRINT = _NPRINT[0][_NPRINT[1]]
    INFO_, oINFO = _INFO
    NFEV_, oNFEV = _NFEV
    NJEV_, oNJEV = _NJEV
    IJUNK_ = [0]
    NROW_ = [0]
    IFLAG_ = [0]
    PAR_ = [0.0]
    TEMP_ = [0.0]
    ERR_ = [0.0]
    SING = False
    I = ITER = J = L = MODECH = 0
    ACTRED = DELTA = DIRDER = EPSMCH = FNORM = FNORM1 = GNORM = PNORM = PRERED = RATIO = SUM = TEMP1 = 0.0
    TEMP2 = XNORM = 0.0
    XERN1 = '        '
    XERN3 = '                '
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    FJAC_, oFJAC_ = _FJAC
    s1FJAC = LDFJAC_[oLDFJAC]
    oFJAC = oFJAC_ - s1FJAC - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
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
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            EPSMCH = d1mach(([4], 0))
            INFO_[oINFO] = 0
            IFLAG_[0] = 0
            NFEV_[oNFEV] = 0
            NJEV_[oNJEV] = 0
            if not (IOPT < 1 or IOPT > 3 or N_[oN] <= 0 or M_[oM] < N_[oN] or LDFJAC_[oLDFJAC] < N_[oN] or FTOL < ZERO or XTOL < ZERO or GTOL < ZERO or MAXFEV <= 0 or FACTOR <= ZERO):
                if IOPT < 3 and LDFJAC_[oLDFJAC] < M_[oM]:
                    _p1 = 300
                    continue
                if MODE == 2:
                    for J in range(1, N_[oN] + 1):
                        if DIAG_[oDIAG+J] <= ZERO:
                            _p1 = 300
                            _j = 300
                            break
                    if _j:
                        _j = 0; continue
                IFLAG_[0] = 1
                IJUNK_[0] = 1
                _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _FJAC, (IJUNK_, 0))
                NFEV_[oNFEV] = 1
                if IFLAG_[0] < 0:
                    _p1 = 300
                    continue
                FNORM = denorm(_M, _FVEC)
                PAR_[0] = ZERO
                ITER = 1
                while True:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            if not NPRINT <= 0:
                                IFLAG_[0] = 0
                                if _imod(ITER - 1, NPRINT) == 0:
                                    _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _FJAC, (IJUNK_, 0))
                                if IFLAG_[0] < 0:
                                    _p1 = 300
                                    _j = 300
                                    break
                            if IOPT != 3:
                                if IOPT != 1:
                                    IFLAG_[0] = 2
                                    _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _FJAC, _LDFJAC)
                                    NJEV_[oNJEV] = NJEV_[oNJEV] + 1
                                    if ITER <= 1:
                                        if IFLAG_[0] < 0:
                                            _p1 = 300
                                            _j = 300
                                            break
                                        MODECH = 1
                                        dckder(_M, _N, _X, _FVEC, _FJAC, _LDFJAC, _WA1, _WA4, ([MODECH], 0), (ERR_, 0))
                                        IFLAG_[0] = 1
                                        _FCN((IFLAG_, 0), _M, _N, _WA1, _WA4, _FJAC, _LDFJAC)
                                        NFEV_[oNFEV] = NFEV_[oNFEV] + 1
                                        if IFLAG_[0] < 0:
                                            _p1 = 300
                                            _j = 300
                                            break
                                        for I in range(1, M_[oM] + 1):
                                            MODECH = 2
                                            dckder(([1], 0), _N, _X, (FVEC_, oFVEC+I), (FJAC_, oFJAC+I+s1FJAC), _LDFJAC, _WA1, (WA4_, oWA4+I), ([MODECH], 0), (ERR_, 0))
                                            if ERR_[0] < CHKLIM:
                                                XERN1 = _pad(_io.sformat('(I8)', [I]), 8)
                                                XERN3 = _pad(_io.sformat('(1PE15.6)', [ERR_[0]]), 16)
                                                xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['DERIVATIVE OF ' + 'FUNCTION ' + XERN1 + ' MAY BE WRONG, ERR = ' + XERN3 + ' TOO CLOSE TO 0.'], 0), ([7], 0), ([0], 0))
                                else:
                                    IFLAG_[0] = 1
                                    dfdjc3(_FCN, _M, _N, _X, _FVEC, _FJAC, _LDFJAC, (IFLAG_, 0), _EPSFCN, _WA4)
                                    NFEV_[oNFEV] = NFEV_[oNFEV] + N_[oN]
                                if IFLAG_[0] < 0:
                                    _p1 = 300
                                    _j = 300
                                    break
                                dqrfac(_M, _N, _FJAC, _LDFJAC, ([True], 0), _IPVT, _N, _WA1, _WA2, _WA3)
                                for I in range(1, M_[oM] + 1):
                                    WA4_[oWA4+I] = FVEC_[oFVEC+I]
                                for J in range(1, N_[oN] + 1):
                                    if FJAC_[oFJAC+J+J*s1FJAC] != ZERO:
                                        SUM = ZERO
                                        for I in range(J, M_[oM] + 1):
                                            SUM = SUM + FJAC_[oFJAC+I+J*s1FJAC]*WA4_[oWA4+I]
                                        TEMP_[0] = -(SUM/FJAC_[oFJAC+J+J*s1FJAC])
                                        for I in range(J, M_[oM] + 1):
                                            WA4_[oWA4+I] = WA4_[oWA4+I] + FJAC_[oFJAC+I+J*s1FJAC]*TEMP_[0]
                                    FJAC_[oFJAC+J+J*s1FJAC] = WA1_[oWA1+J]
                                    QTF_[oQTF+J] = WA4_[oWA4+J]
                            else:
                                for J in range(1, N_[oN] + 1):
                                    QTF_[oQTF+J] = ZERO
                                    for I in range(1, N_[oN] + 1):
                                        FJAC_[oFJAC+I+J*s1FJAC] = ZERO
                                for I in range(1, M_[oM] + 1):
                                    NROW_[0] = I
                                    IFLAG_[0] = 3
                                    _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _WA3, (NROW_, 0))
                                    if IFLAG_[0] < 0:
                                        _p1 = 300
                                        _j = 300
                                        break
                                    if not ITER > 1:
                                        MODECH = 1
                                        dckder(_M, _N, _X, _FVEC, _FJAC, _LDFJAC, _WA1, _WA4, ([MODECH], 0), (ERR_, 0))
                                        if I == 1:
                                            IFLAG_[0] = 1
                                            _FCN((IFLAG_, 0), _M, _N, _WA1, _WA4, _FJAC, (NROW_, 0))
                                            NFEV_[oNFEV] = NFEV_[oNFEV] + 1
                                            if IFLAG_[0] < 0:
                                                _p1 = 300
                                                _j = 300
                                                break
                                        MODECH = 2
                                        dckder(([1], 0), _N, _X, (FVEC_, oFVEC+I), _WA3, ([1], 0), _WA1, (WA4_, oWA4+I), ([MODECH], 0), (ERR_, 0))
                                        if ERR_[0] < CHKLIM:
                                            XERN1 = _pad(_io.sformat('(I8)', [I]), 8)
                                            XERN3 = _pad(_io.sformat('(1PE15.6)', [ERR_[0]]), 16)
                                            xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['DERIVATIVE OF FUNCTION ' + XERN1 + ' MAY BE WRONG, ERR = ' + XERN3 + ' TOO CLOSE TO 0.'], 0), ([7], 0), ([0], 0))
                                    TEMP_[0] = FVEC_[oFVEC+I]
                                    dwupdt(_N, _FJAC, _LDFJAC, _WA3, _QTF, (TEMP_, 0), _WA1, _WA2)
                                if _j: break
                                NJEV_[oNJEV] = NJEV_[oNJEV] + 1
                                SING = False
                                for J in range(1, N_[oN] + 1):
                                    if FJAC_[oFJAC+J+J*s1FJAC] == ZERO:
                                        SING = True
                                    IPVT_[oIPVT+J] = J
                                    WA2_[oWA2+J] = denorm(([J], 0), (FJAC_, oFJAC+J*s1FJAC+1))
                                if not SING:
                                    _p2 = 560
                                    continue
                                dqrfac(_N, _N, _FJAC, _LDFJAC, ([True], 0), _IPVT, _N, _WA1, _WA2, _WA3)
                                for J in range(1, N_[oN] + 1):
                                    if FJAC_[oFJAC+J+J*s1FJAC] != ZERO:
                                        SUM = ZERO
                                        for I in range(J, N_[oN] + 1):
                                            SUM = SUM + FJAC_[oFJAC+I+J*s1FJAC]*QTF_[oQTF+I]
                                        TEMP_[0] = -(SUM/FJAC_[oFJAC+J+J*s1FJAC])
                                        for I in range(J, N_[oN] + 1):
                                            QTF_[oQTF+I] = QTF_[oQTF+I] + FJAC_[oFJAC+I+J*s1FJAC]*TEMP_[0]
                                    FJAC_[oFJAC+J+J*s1FJAC] = WA1_[oWA1+J]
                            _p2 = 560
                        if _p2 == 560:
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
                            GNORM = ZERO
                            if FNORM != ZERO:
                                for J in range(1, N_[oN] + 1):
                                    L = IPVT_[oIPVT+J]
                                    if WA2_[oWA2+L] != ZERO:
                                        SUM = ZERO
                                        for I in range(1, J + 1):
                                            SUM = SUM + FJAC_[oFJAC+I+J*s1FJAC]*(QTF_[oQTF+I]/FNORM)
                                        GNORM = max(GNORM, abs(SUM/WA2_[oWA2+L]))
                            if GNORM <= GTOL:
                                INFO_[oINFO] = 4
                            if INFO_[oINFO] != 0:
                                _p1 = 300
                                _j = 300
                                break
                            if MODE != 2:
                                for J in range(1, N_[oN] + 1):
                                    DIAG_[oDIAG+J] = max(DIAG_[oDIAG+J], WA2_[oWA2+J])
                            while True:
                                dmpar(_N, _FJAC, _LDFJAC, _IPVT, _DIAG, _QTF, ([DELTA], 0), (PAR_, 0), _WA1, _WA2, _WA3, _WA4)
                                for J in range(1, N_[oN] + 1):
                                    WA1_[oWA1+J] = -WA1_[oWA1+J]
                                    WA2_[oWA2+J] = X_[oX+J] + WA1_[oWA1+J]
                                    WA3_[oWA3+J] = DIAG_[oDIAG+J]*WA1_[oWA1+J]
                                PNORM = denorm(_N, _WA3)
                                if ITER == 1:
                                    DELTA = min(DELTA, PNORM)
                                IFLAG_[0] = 1
                                _FCN((IFLAG_, 0), _M, _N, _WA2, _WA4, _FJAC, (IJUNK_, 0))
                                NFEV_[oNFEV] = NFEV_[oNFEV] + 1
                                if IFLAG_[0] < 0:
                                    _p1 = 300
                                    _j = 300
                                    break
                                FNORM1 = denorm(_M, _WA4)
                                ACTRED = -ONE
                                if P1*FNORM1 < FNORM:
                                    ACTRED = ONE - (FNORM1/FNORM)**2
                                for J in range(1, N_[oN] + 1):
                                    WA3_[oWA3+J] = ZERO
                                    L = IPVT_[oIPVT+J]
                                    TEMP_[0] = WA1_[oWA1+L]
                                    for I in range(1, J + 1):
                                        WA3_[oWA3+I] = WA3_[oWA3+I] + FJAC_[oFJAC+I+J*s1FJAC]*TEMP_[0]
                                TEMP1 = denorm(_N, _WA3)/FNORM
                                TEMP2 = sqrt(PAR_[0])*PNORM/FNORM
                                PRERED = TEMP1*TEMP1 + TEMP2*TEMP2/P5
                                DIRDER = -(TEMP1*TEMP1 + TEMP2*TEMP2)
                                RATIO = ZERO
                                if PRERED != ZERO:
                                    RATIO = ACTRED/PRERED
                                if not RATIO > P25:
                                    if ACTRED >= ZERO:
                                        TEMP_[0] = P5
                                    if ACTRED < ZERO:
                                        TEMP_[0] = P5*DIRDER/(DIRDER + P5*ACTRED)
                                    if P1*FNORM1 >= FNORM or TEMP_[0] < P1:
                                        TEMP_[0] = P1
                                    DELTA = TEMP_[0]*min(DELTA, PNORM/P1)
                                    PAR_[0] = PAR_[0]/TEMP_[0]
                                else:
                                    if not (PAR_[0] != ZERO and RATIO < P75):
                                        DELTA = PNORM/P5
                                        PAR_[0] = P5*PAR_[0]
                                if not RATIO < P0001:
                                    for J in range(1, N_[oN] + 1):
                                        X_[oX+J] = WA2_[oWA2+J]
                                        WA2_[oWA2+J] = DIAG_[oDIAG+J]*X_[oX+J]
                                    for I in range(1, M_[oM] + 1):
                                        FVEC_[oFVEC+I] = WA4_[oWA4+I]
                                    XNORM = denorm(_N, _WA2)
                                    FNORM = FNORM1
                                    ITER = ITER + 1
                                if abs(ACTRED) <= FTOL and PRERED <= FTOL and P5*RATIO <= ONE:
                                    INFO_[oINFO] = 1
                                if DELTA <= XTOL*XNORM:
                                    INFO_[oINFO] = 2
                                if abs(ACTRED) <= FTOL and PRERED <= FTOL and P5*RATIO <= ONE and INFO_[oINFO] == 2:
                                    INFO_[oINFO] = 3
                                if INFO_[oINFO] != 0:
                                    _p1 = 300
                                    _j = 300
                                    break
                                if NFEV_[oNFEV] >= MAXFEV:
                                    INFO_[oINFO] = 5
                                if abs(ACTRED) <= EPSMCH and PRERED <= EPSMCH and P5*RATIO <= ONE:
                                    INFO_[oINFO] = 6
                                if DELTA <= EPSMCH*XNORM:
                                    INFO_[oINFO] = 7
                                if GNORM <= EPSMCH:
                                    INFO_[oINFO] = 8
                                if INFO_[oINFO] != 0:
                                    _p1 = 300
                                    _j = 300
                                    break
                                if RATIO < P0001:
                                    continue
                                break
                            if _j: break
                            _j = 30
                            break
                        break
                    if _j in (30,):
                        _j = 0; continue
                    if _j: break
                    break
                if _j:
                    _j = 0; continue
            _p1 = 300
        if _p1 == 300:
            if IFLAG_[0] < 0:
                INFO_[oINFO] = IFLAG_[0]
            IFLAG_[0] = 0
            if NPRINT > 0:
                _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _FJAC, (IJUNK_, 0))
            if INFO_[oINFO] < 0:
                xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['EXECUTION TERMINATED BECAUSE USER SET IFLAG NEGATIVE.'], 0), ([1], 0), ([1], 0))
            if INFO_[oINFO] == 0:
                xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
            if INFO_[oINFO] == 4:
                xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['THIRD CONVERGENCE CONDITION, CHECK RESULTS BEFORE ACCEPTING.'], 0), ([1], 0), ([1], 0))
            if INFO_[oINFO] == 5:
                xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['TOO MANY FUNCTION EVALUATIONS.'], 0), ([9], 0), ([1], 0))
            if INFO_[oINFO] >= 6:
                xermsg((['SLATEC'], 0), (['DNLS1'], 0), (['TOLERANCES TOO SMALL, NO FURTHER IMPROVEMENT POSSIBLE.'], 0), ([3], 0), ([1], 0))
            return
        break
