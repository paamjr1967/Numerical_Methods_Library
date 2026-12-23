def dplpfl(_MRELAS, _NVARS, _IENTER, _ILEAVE, _IBASIS, _IND, _IBB, _THETA, _DIRNRM, _RPRNRM, _CSC, _WW, _BL, _BU, _ERP, _RPRIM, _PRIMAL, _FINITE, _ZEROLV):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    IENTER = _IENTER[0][_IENTER[1]]
    ILEAVE_, oILEAVE = _ILEAVE
    THETA_, oTHETA = _THETA
    DIRNRM = _DIRNRM[0][_DIRNRM[1]]
    RPRNRM = _RPRNRM[0][_RPRNRM[1]]
    FINITE_, oFINITE = _FINITE
    ZEROLV_, oZEROLV = _ZEROLV
    BOUND = RATIO = ZERO = 0.0
    J = I = N20005 = N20036 = 0
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    IBB_, oIBB_ = _IBB
    oIBB = oIBB_ - 1
    CSC_, oCSC_ = _CSC
    oCSC = oCSC_ - 1
    WW_, oWW_ = _WW
    oWW = oWW_ - 1
    BL_, oBL_ = _BL
    oBL = oBL_ - 1
    BU_, oBU_ = _BU
    oBU = oBU_ - 1
    ERP_, oERP_ = _ERP
    oERP = oERP_ - 1
    RPRIM_, oRPRIM_ = _RPRIM
    oRPRIM = oRPRIM_ - 1
    PRIMAL_, oPRIMAL_ = _PRIMAL
    oPRIMAL = oPRIMAL_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            ZERO = 0.0
            FINITE_[oFINITE] = False
            J = IBASIS_[oIBASIS+IENTER]
            if IND_[oIND+J] == 3:
                THETA_[oTHETA] = BU_[oBU+J] - BL_[oBL+J]
                if J <= NVARS:
                    THETA_[oTHETA] = THETA_[oTHETA]/CSC_[oCSC+J]
                FINITE_[oFINITE] = True
                ILEAVE_[oILEAVE] = IENTER
            I = 1
            N20005 = MRELAS
            _p1 = 20006
            continue
        if _p1 == 20005:
            I = I + 1
            _p1 = 20006
        if _p1 == 20006:
            if not N20005 - I < 0:
                J = IBASIS_[oIBASIS+I]
                if IND_[oIND+J] == 4:
                    _p1 = 20005
                    continue
                if abs(WW_[oWW+I]) <= DIRNRM*ERP_[oERP+I]:
                    _p1 = 20005
                    continue
                if WW_[oWW+I] > ZERO:
                    if abs(RPRIM_[oRPRIM+I]) <= RPRNRM*ERP_[oERP+I]:
                        THETA_[oTHETA] = ZERO
                        ILEAVE_[oILEAVE] = I
                        FINITE_[oFINITE] = True
                        _p1 = 20008
                        continue
                    if RPRIM_[oRPRIM+I] > ZERO:
                        RATIO = RPRIM_[oRPRIM+I]/WW_[oWW+I]
                        if not FINITE_[oFINITE]:
                            ILEAVE_[oILEAVE] = I
                            THETA_[oTHETA] = RATIO
                            FINITE_[oFINITE] = True
                        else:
                            if RATIO < THETA_[oTHETA]:
                                ILEAVE_[oILEAVE] = I
                                THETA_[oTHETA] = RATIO
                else:
                    if PRIMAL_[oPRIMAL+I + NVARS] < ZERO:
                        RATIO = RPRIM_[oRPRIM+I]/WW_[oWW+I]
                        if RATIO < ZERO:
                            RATIO = ZERO
                        if not FINITE_[oFINITE]:
                            ILEAVE_[oILEAVE] = I
                            THETA_[oTHETA] = RATIO
                            FINITE_[oFINITE] = True
                        else:
                            if RATIO < THETA_[oTHETA]:
                                ILEAVE_[oILEAVE] = I
                                THETA_[oTHETA] = RATIO
                    else:
                        if IND_[oIND+J] == 3 and PRIMAL_[oPRIMAL+I + NVARS] == ZERO:
                            BOUND = BU_[oBU+J] - BL_[oBL+J]
                            if J <= NVARS:
                                BOUND = BOUND/CSC_[oCSC+J]
                            RATIO = (BOUND - RPRIM_[oRPRIM+I])/-WW_[oWW+I]
                            if not FINITE_[oFINITE]:
                                ILEAVE_[oILEAVE] = -I
                                THETA_[oTHETA] = RATIO
                                FINITE_[oFINITE] = True
                            else:
                                if RATIO < THETA_[oTHETA]:
                                    ILEAVE_[oILEAVE] = -I
                                    THETA_[oTHETA] = RATIO
                _p1 = 20005
                continue
            _p1 = 20008
        if _p1 == 20008:
            if not FINITE_[oFINITE]:
                return
            ZEROLV_[oZEROLV] = True
            I = 1
            N20036 = MRELAS
            _p1 = 20037
            continue
        if _p1 == 20036:
            I = I + 1
            _p1 = 20037
        if _p1 == 20037:
            if N20036 - I < 0:
                return
            ZEROLV_[oZEROLV] = ZEROLV_[oZEROLV] and abs(THETA_[oTHETA]*WW_[oWW+I]) <= ERP_[oERP+I]*RPRNRM
            if not ZEROLV_[oZEROLV]:
                return
            _p1 = 20036
            continue
        break
