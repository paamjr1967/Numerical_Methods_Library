from .dasum import dasum
from .dcopy import dcopy
from .dpnnzr import dpnnzr

def dpinit(_MRELAS, _NVARS, _COSTS, _BL, _BU, _IND, _PRIMAL, _INFO, _AMAT, _CSC, _COSTSC, _COLNRM, _XLAMDA, _ANORM, _RHS, _RHSNRM, _IBASIS, _IBB, _IMAT, _LOPT):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    INFO = _INFO[0][_INFO[1]]
    COSTSC_, oCOSTSC = _COSTSC
    XLAMDA_, oXLAMDA = _XLAMDA
    ANORM_, oANORM = _ANORM
    RHSNRM_, oRHSNRM = _RHSNRM
    AIJ_ = [0.0]
    I_ = [0]
    IPLACE_ = [0]
    CMAX = CSUM = ONE = SCALR = TESTSC = ZERO = 0.0
    CONTIN = USRBAS = COLSCP = CSTSCP = MINPRB = False
    J = N20007 = N20019 = N20028 = N20041 = N20056 = N20066 = N20070 = N20074 = IP = N20078 = 0
    COSTS_, oCOSTS_ = _COSTS
    oCOSTS = oCOSTS_ - 1
    BL_, oBL_ = _BL
    oBL = oBL_ - 1
    BU_, oBU_ = _BU
    oBU = oBU_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    PRIMAL_, oPRIMAL_ = _PRIMAL
    oPRIMAL = oPRIMAL_ - 1
    AMAT_, oAMAT_ = _AMAT
    oAMAT = oAMAT_ - 1
    CSC_, oCSC_ = _CSC
    oCSC = oCSC_ - 1
    COLNRM_, oCOLNRM_ = _COLNRM
    oCOLNRM = oCOLNRM_ - 1
    RHS_, oRHS_ = _RHS
    oRHS = oRHS_ - 1
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    IBB_, oIBB_ = _IBB
    oIBB = oIBB_ - 1
    IMAT_, oIMAT_ = _IMAT
    oIMAT = oIMAT_ - 1
    LOPT_, oLOPT_ = _LOPT
    oLOPT = oLOPT_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ZERO = 0.0
            ONE = 1.0
            CONTIN = LOPT_[oLOPT+1]
            USRBAS = LOPT_[oLOPT+2]
            COLSCP = LOPT_[oLOPT+5]
            CSTSCP = LOPT_[oLOPT+6]
            MINPRB = LOPT_[oLOPT+7]
            _p1 = 30001
            continue
        if _p1 == 20002:
            _p1 = 30002
            continue
        if _p1 == 30001:
            if not COLSCP:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        J = 1
                        N20007 = NVARS
                        _p2 = 20008
                        continue
                    if _p2 == 20007:
                        J = J + 1
                        _p2 = 20008
                    if _p2 == 20008:
                        if not N20007 - J < 0:
                            CMAX = ZERO
                            I_[0] = 0
                            while True:
                                dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                                if I_[0] != 0:
                                    CMAX = max(CMAX, abs(AIJ_[0]))
                                    continue
                                break
                            if CMAX == ZERO:
                                CSC_[oCSC+J] = ONE
                            else:
                                CSC_[oCSC+J] = ONE/CMAX
                            _p2 = 20007
                            continue
                    break
            ANORM_[oANORM] = ZERO
            J = 1
            N20019 = NVARS
            _p1 = 20020
            continue
        if _p1 == 20019:
            J = J + 1
            _p1 = 20020
        if _p1 == 20020:
            if not N20019 - J < 0:
                PRIMAL_[oPRIMAL+J] = ZERO
                CSUM = ZERO
                I_[0] = 0
                while True:
                    dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                    if not I_[0] <= 0:
                        PRIMAL_[oPRIMAL+J] = PRIMAL_[oPRIMAL+J] + AIJ_[0]
                        CSUM = CSUM + abs(AIJ_[0])
                        continue
                    break
                if IND_[oIND+J] == 2:
                    CSC_[oCSC+J] = -CSC_[oCSC+J]
                PRIMAL_[oPRIMAL+J] = PRIMAL_[oPRIMAL+J]*CSC_[oCSC+J]
                COLNRM_[oCOLNRM+J] = abs(CSC_[oCSC+J]*CSUM)
                ANORM_[oANORM] = max(ANORM_[oANORM], COLNRM_[oCOLNRM+J])
                _p1 = 20019
                continue
            TESTSC = ZERO
            J = 1
            N20028 = NVARS
            _p1 = 20029
            continue
        if _p1 == 20028:
            J = J + 1
            _p1 = 20029
        if _p1 == 20029:
            if not N20028 - J < 0:
                TESTSC = max(TESTSC, abs(CSC_[oCSC+J]*COSTS_[oCOSTS+J]))
                _p1 = 20028
                continue
            if not CSTSCP:
                if TESTSC > ZERO:
                    COSTSC_[oCOSTSC] = ONE/TESTSC
                else:
                    COSTSC_[oCOSTSC] = ONE
            XLAMDA_[oXLAMDA] = (COSTSC_[oCOSTSC] + COSTSC_[oCOSTSC])*TESTSC
            if XLAMDA_[oXLAMDA] == ZERO:
                XLAMDA_[oXLAMDA] = ONE
            if not MINPRB:
                COSTSC_[oCOSTSC] = -COSTSC_[oCOSTSC]
            _p1 = 20002
            continue
        if _p1 == 30002:
            dcopy(_MRELAS, ([ZERO], 0), ([0], 0), _RHS, ([1], 0))
            J = 1
            N20041 = NVARS
            _p1 = 20042
            continue
        if _p1 == 20041:
            J = J + 1
            _p1 = 20042
        if _p1 == 20042:
            if not N20041 - J < 0:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        if IND_[oIND+J] == 1:
                            SCALR = -BL_[oBL+J]
                        else:
                            if IND_[oIND+J] == 2:
                                SCALR = -BU_[oBU+J]
                                _p3 = 20046
                                continue
                            if IND_[oIND+J] == 3:
                                SCALR = -BL_[oBL+J]
                                _p3 = 20046
                                continue
                            if IND_[oIND+J] == 4:
                                SCALR = ZERO
                        _p3 = 20046
                    if _p3 == 20046:
                        if SCALR != ZERO:
                            I_[0] = 0
                            while True:
                                dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                                if not I_[0] <= 0:
                                    RHS_[oRHS+I_[0]] = SCALR*AIJ_[0] + RHS_[oRHS+I_[0]]
                                    continue
                                break
                        _p1 = 20041
                        _j = 20041
                        break
                    break
                if _j:
                    _j = 0; continue
            I_[0] = NVARS + 1
            N20056 = NVARS + MRELAS
            _p1 = 20057
            continue
        if _p1 == 20056:
            I_[0] = I_[0] + 1
            _p1 = 20057
        if _p1 == 20057:
            if not N20056 - I_[0] < 0:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        if IND_[oIND+I_[0]] == 1:
                            SCALR = BL_[oBL+I_[0]]
                        else:
                            if IND_[oIND+I_[0]] == 2:
                                SCALR = BU_[oBU+I_[0]]
                                _p4 = 20061
                                continue
                            if IND_[oIND+I_[0]] == 3:
                                SCALR = BL_[oBL+I_[0]]
                                _p4 = 20061
                                continue
                            if IND_[oIND+I_[0]] == 4:
                                SCALR = ZERO
                        _p4 = 20061
                    if _p4 == 20061:
                        RHS_[oRHS+I_[0] - NVARS] = RHS_[oRHS+I_[0] - NVARS] + SCALR
                        _p1 = 20056
                        _j = 20056
                        break
                    break
                if _j:
                    _j = 0; continue
            RHSNRM_[oRHSNRM] = dasum(_MRELAS, _RHS, ([1], 0))
            if not (CONTIN or USRBAS):
                _p5 = 0
                while True:
                    if _p5 == 0:
                        J = 1
                        N20066 = MRELAS
                        _p5 = 20067
                        continue
                    if _p5 == 20066:
                        J = J + 1
                        _p5 = 20067
                    if _p5 == 20067:
                        if not N20066 - J < 0:
                            IBASIS_[oIBASIS+J] = NVARS + J
                            _p5 = 20066
                            continue
                    break
            J = 1
            N20070 = NVARS + MRELAS
            _p1 = 20071
            continue
        if _p1 == 20070:
            J = J + 1
            _p1 = 20071
        if _p1 == 20071:
            if not N20070 - J < 0:
                IBB_[oIBB+J] = 1
                _p1 = 20070
                continue
            J = 1
            N20074 = MRELAS
            _p1 = 20075
            continue
        if _p1 == 20074:
            J = J + 1
            _p1 = 20075
        if _p1 == 20075:
            if not N20074 - J < 0:
                IBB_[oIBB+IBASIS_[oIBASIS+J]] = -1
                _p1 = 20074
                continue
            IP = MRELAS
            J = 1
            N20078 = NVARS + MRELAS
            _p1 = 20079
            continue
        if _p1 == 20078:
            J = J + 1
            _p1 = 20079
        if _p1 == 20079:
            if N20078 - J < 0:
                return
            if IBB_[oIBB+J] > 0:
                IP = IP + 1
                IBASIS_[oIBASIS+IP] = J
            _p1 = 20078
            continue
        break
