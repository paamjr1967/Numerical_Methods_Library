from .._rt import _imod
from .dasum import dasum
from .dcopy import dcopy
from .ddot import ddot
from .dplpdm import dplpdm
from .dpnnzr import dpnnzr
from .dprwpg import dprwpg
from .idloc import idloc
from .la05bd import la05bd
from .la05cd import la05cd
from .xermsg import xermsg

def dplpmu(_MRELAS, _NVARS, _LMX, _LBM, _NREDC, _INFO, _IENTER, _ILEAVE, _IOPT, _NPP, _JSTRT, _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, _ANORM, _EPS, _UU, _GG, _RPRNRM, _ERDNRM, _DULNRM, _THETA, _COSTSC, _XLAMDA, _RHSNRM, _AMAT, _BASMAT, _CSC, _WR, _RPRIM, _WW, _BU, _BL, _RHS, _ERD, _ERP, _RZ, _RG, _COLNRM, _COSTS, _PRIMAL, _DUALS, _SINGLR, _REDBAS, _ZEROLV, _STPEDG):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    LMX = _LMX[0][_LMX[1]]
    LBM = _LBM[0][_LBM[1]]
    NREDC_, oNREDC = _NREDC
    INFO_, oINFO = _INFO
    IENTER = _IENTER[0][_IENTER[1]]
    ILEAVE = _ILEAVE[0][_ILEAVE[1]]
    IOPT = _IOPT[0][_IOPT[1]]
    NPP = _NPP[0][_NPP[1]]
    JSTRT_, oJSTRT = _JSTRT
    ANORM_, oANORM = _ANORM
    EPS = _EPS[0][_EPS[1]]
    UU_, oUU = _UU
    GG_, oGG = _GG
    RPRNRM_, oRPRNRM = _RPRNRM
    ERDNRM = _ERDNRM[0][_ERDNRM[1]]
    DULNRM_, oDULNRM = _DULNRM
    THETA_, oTHETA = _THETA
    COSTSC = _COSTSC[0][_COSTSC[1]]
    XLAMDA = _XLAMDA[0][_XLAMDA[1]]
    RHSNRM_, oRHSNRM = _RHSNRM
    SINGLR_, oSINGLR = _SINGLR
    REDBAS_, oREDBAS = _REDBAS
    ZEROLV = _ZEROLV[0][_ZEROLV[1]]
    STPEDG = _STPEDG[0][_STPEDG[1]]
    AIJ_ = [0.0]
    I_ = [0]
    IPLACE_ = [0]
    ALPHA = GAMMA = GQ = ONE = RZJ = SCALR = TWO = WP = ZERO = RCOST = CNORM = 0.0
    PAGEPL = TRANS = False
    LPG = N20002 = IBAS = NPR001 = K = N20018 = NERR = NPR003 = NNEGRC = J = ILOW = IL1 = 0
    IPAGE = IHI = IU1 = KEY = N20121 = 0
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    IMAT_, oIMAT_ = _IMAT
    oIMAT = oIMAT_ - 1
    IBRC_, oIBRC_ = _IBRC
    s1IBRC = LBM
    oIBRC = oIBRC_ - s1IBRC - 1
    IPR_, oIPR_ = _IPR
    oIPR = oIPR_ - 1
    IWR_, oIWR_ = _IWR
    oIWR = oIWR_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    IBB_, oIBB_ = _IBB
    oIBB = oIBB_ - 1
    AMAT_, oAMAT_ = _AMAT
    oAMAT = oAMAT_ - 1
    BASMAT_, oBASMAT_ = _BASMAT
    oBASMAT = oBASMAT_ - 1
    CSC_, oCSC_ = _CSC
    oCSC = oCSC_ - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    RPRIM_, oRPRIM_ = _RPRIM
    oRPRIM = oRPRIM_ - 1
    WW_, oWW_ = _WW
    oWW = oWW_ - 1
    BU_, oBU_ = _BU
    oBU = oBU_ - 1
    BL_, oBL_ = _BL
    oBL = oBL_ - 1
    RHS_, oRHS_ = _RHS
    oRHS = oRHS_ - 1
    ERD_, oERD_ = _ERD
    oERD = oERD_ - 1
    ERP_, oERP_ = _ERP
    oERP = oERP_ - 1
    RZ_, oRZ_ = _RZ
    oRZ = oRZ_ - 1
    RG_, oRG_ = _RG
    oRG = oRG_ - 1
    COLNRM_, oCOLNRM_ = _COLNRM
    oCOLNRM = oCOLNRM_ - 1
    COSTS_, oCOSTS_ = _COSTS
    oCOSTS = oCOSTS_ - 1
    PRIMAL_, oPRIMAL_ = _PRIMAL
    oPRIMAL = oPRIMAL_ - 1
    DUALS_, oDUALS_ = _DUALS
    oDUALS = oDUALS_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ZERO = 0.0
            ONE = 1.0
            TWO = 2.0
            LPG = LMX - (NVARS + 4)
            I_[0] = 1
            N20002 = MRELAS
            _p1 = 20003
            continue
        if _p1 == 20002:
            I_[0] = I_[0] + 1
            _p1 = 20003
        if _p1 == 20003:
            if not N20002 - I_[0] < 0:
                RPRIM_[oRPRIM+I_[0]] = RPRIM_[oRPRIM+I_[0]] - THETA_[oTHETA]*WW_[oWW+I_[0]]
                _p1 = 20002
                continue
            if not ILEAVE < 0:
                _p1 = 20006
                continue
            IBAS = IBASIS_[oIBASIS+abs(ILEAVE)]
            SCALR = RPRIM_[oRPRIM+abs(ILEAVE)]
            NPR001 = 20009
            _p1 = 30001
            continue
        if _p1 == 20009:
            IBB_[oIBB+IBAS] = abs(IBB_[oIBB+IBAS]) + 1
            _p1 = 20006
        if _p1 == 20006:
            if not IENTER == ILEAVE:
                _p1 = 20010
                continue
            IBAS = IBASIS_[oIBASIS+IENTER]
            SCALR = THETA_[oTHETA]
            if _imod(IBB_[oIBB+IBAS], 2) == 0:
                SCALR = -SCALR
            NPR001 = 20013
            _p1 = 30001
            continue
        if _p1 == 20013:
            IBB_[oIBB+IBAS] = IBB_[oIBB+IBAS] + 1
            _p1 = 20011
            continue
        if _p1 == 20010:
            IBAS = IBASIS_[oIBASIS+IENTER]
            if not (IND_[oIND+IBAS] == 3 and _imod(IBB_[oIBB+IBAS], 2) == 0):
                _p1 = 20014
                continue
            SCALR = -(BU_[oBU+IBAS] - BL_[oBL+IBAS])
            if IBAS <= NVARS:
                SCALR = SCALR/CSC_[oCSC+IBAS]
            NPR001 = 20017
            _p1 = 30001
            continue
        if _p1 == 20017:
            THETA_[oTHETA] = -SCALR - THETA_[oTHETA]
            IBB_[oIBB+IBAS] = IBB_[oIBB+IBAS] + 1
            _p1 = 20014
        if _p1 == 20014:
            RPRIM_[oRPRIM+abs(ILEAVE)] = THETA_[oTHETA]
            IBB_[oIBB+IBAS] = -abs(IBB_[oIBB+IBAS])
            I_[0] = IBASIS_[oIBASIS+abs(ILEAVE)]
            IBB_[oIBB+I_[0]] = abs(IBB_[oIBB+I_[0]])
            if PRIMAL_[oPRIMAL+abs(ILEAVE) + NVARS] > ZERO:
                IBB_[oIBB+I_[0]] = IBB_[oIBB+I_[0]] + 1
            _p1 = 20011
        if _p1 == 20011:
            IBAS = IBASIS_[oIBASIS+IENTER]
            IBASIS_[oIBASIS+IENTER] = IBASIS_[oIBASIS+abs(ILEAVE)]
            IBASIS_[oIBASIS+abs(ILEAVE)] = IBAS
            if ZEROLV:
                IBASIS_[oIBASIS+IENTER] = -abs(IBASIS_[oIBASIS+IENTER])
            RPRNRM_[oRPRNRM] = max(RPRNRM_[oRPRNRM], dasum(_MRELAS, _RPRIM, ([1], 0)))
            K = 1
            N20018 = MRELAS
            _p1 = 20019
            continue
        if _p1 == 20018:
            K = K + 1
            _p1 = 20019
        if _p1 == 20019:
            if N20018 - K < 0:
                _p1 = 20020
                continue
            if not (PRIMAL_[oPRIMAL+K + NVARS] != ZERO and abs(RPRIM_[oRPRIM+K]) <= RPRNRM_[oRPRNRM]*ERP_[oERP+K]):
                _p1 = 20022
                continue
            if not PRIMAL_[oPRIMAL+K + NVARS] > ZERO:
                _p1 = 20025
                continue
            IBAS = IBASIS_[oIBASIS+K]
            SCALR = -(BU_[oBU+IBAS] - BL_[oBL+IBAS])
            if IBAS <= NVARS:
                SCALR = SCALR/CSC_[oCSC+IBAS]
            NPR001 = 20028
            _p1 = 30001
            continue
        if _p1 == 20028:
            RPRIM_[oRPRIM+K] = -SCALR
            RPRNRM_[oRPRNRM] = RPRNRM_[oRPRNRM] - SCALR
            _p1 = 20025
        if _p1 == 20025:
            PRIMAL_[oPRIMAL+K + NVARS] = ZERO
            _p1 = 20022
        if _p1 == 20022:
            _p1 = 20018
            continue
        if _p1 == 20020:
            if not IENTER != ILEAVE:
                _p1 = 20029
                continue
            PRIMAL_[oPRIMAL+abs(ILEAVE) + NVARS] = ZERO
            WP = WW_[oWW+abs(ILEAVE)]
            GQ = ddot(_MRELAS, _WW, ([1], 0), _WW, ([1], 0)) + ONE
            TRANS = True
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
            la05cd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _DUALS, _GG, _UU, ([abs(ILEAVE)], 0))
            REDBAS_[oREDBAS] = False
            if not GG_[oGG] < ZERO:
                _p1 = 20032
                continue
            dplpdm(_MRELAS, _NVARS, _LMX, _LBM, _NREDC, _INFO, _IOPT, _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, _ANORM, _EPS, _UU, _GG, _AMAT, _BASMAT, _CSC, _WR, _SINGLR, _REDBAS)
            if SINGLR_[oSINGLR]:
                NERR = 26
                xermsg((['SLATEC'], 0), (['DPLPMU'], 0), (['IN DSPLP, MOVED TO A SINGULAR POINT. THIS SHOULD NOT HAPPEN.'], 0), ([NERR], 0), _IOPT)
                INFO_[oINFO] = -NERR
                return
            _p1 = 30002
            continue
        if _p1 == 20038:
            _p1 = 20032
        if _p1 == 20032:
            if not STPEDG:
                _p1 = 20039
                continue
            dcopy(_MRELAS, ([ZERO], 0), ([0], 0), _ERD, ([1], 0))
            ERD_[oERD+abs(ILEAVE)] = ONE
            TRANS = True
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _ERD, ([TRANS], 0))
            NPR003 = 20042
            _p1 = 30003
            continue
        if _p1 == 20042:
            PAGEPL = True
            dcopy(([NVARS + MRELAS], 0), ([ZERO], 0), ([0], 0), _RZ, ([1], 0))
            NNEGRC = 0
            J = JSTRT_[oJSTRT]
            while True:
                if IBB_[oIBB+J] <= 0:
                    PAGEPL = True
                    RG_[oRG+J] = ONE
                else:
                    if J <= NVARS:
                        _p2 = 0
                        while True:
                            if _p2 == 0:
                                RZJ = COSTS_[oCOSTS+J]*COSTSC
                                ALPHA = ZERO
                                GAMMA = ZERO
                                if J == 1:
                                    ILOW = NVARS + 5
                                else:
                                    ILOW = IMAT_[oIMAT+J+3] + 1
                                if PAGEPL:
                                    IL1 = idloc(([ILOW], 0), _AMAT, _IMAT)
                                    if IL1 >= LMX - 1:
                                        ILOW = ILOW + 2
                                        IL1 = idloc(([ILOW], 0), _AMAT, _IMAT)
                                    IPAGE = abs(IMAT_[oIMAT+LMX-1])
                                else:
                                    IL1 = IHI + 1
                                IHI = IMAT_[oIMAT+J+4] - (ILOW - IL1)
                                while True:
                                    IU1 = min(LMX - 2, IHI)
                                    if not IL1 > IU1:
                                        _r3 = range(IL1, IU1 + 1)
                                        for I_[0] in _r3:
                                            RZJ = RZJ - AMAT_[oAMAT+I_[0]]*DUALS_[oDUALS+IMAT_[oIMAT+I_[0]]]
                                            ALPHA = ALPHA + AMAT_[oAMAT+I_[0]]*ERD_[oERD+IMAT_[oIMAT+I_[0]]]
                                            GAMMA = GAMMA + AMAT_[oAMAT+I_[0]]*WW_[oWW+IMAT_[oIMAT+I_[0]]]
                                        else: I_[0] = _r3.start + len(_r3)*_r3.step
                                        if IHI <= LMX - 2:
                                            _p2 = 20061
                                            _j = 20061
                                            break
                                        IPAGE = IPAGE + 1
                                        KEY = 1
                                        dprwpg(([KEY], 0), ([IPAGE], 0), ([LPG], 0), _AMAT, _IMAT)
                                        IL1 = NVARS + 5
                                        IHI = IHI - LPG
                                        continue
                                    break
                                if _j:
                                    _j = 0; continue
                                _p2 = 20061
                            if _p2 == 20061:
                                PAGEPL = IHI == LMX - 2
                                RZ_[oRZ+J] = RZJ*CSC_[oCSC+J]
                                ALPHA = ALPHA*CSC_[oCSC+J]
                                GAMMA = GAMMA*CSC_[oCSC+J]
                                RG_[oRG+J] = max(RG_[oRG+J] - TWO*ALPHA*GAMMA + ALPHA*ALPHA*GQ, ONE + ALPHA*ALPHA)
                            break
                    else:
                        PAGEPL = True
                        SCALR = -ONE
                        if IND_[oIND+J] == 2:
                            SCALR = ONE
                        I_[0] = J - NVARS
                        ALPHA = SCALR*ERD_[oERD+I_[0]]
                        RZ_[oRZ+J] = -(SCALR*DUALS_[oDUALS+I_[0]])
                        GAMMA = SCALR*WW_[oWW+I_[0]]
                        RG_[oRG+J] = max(RG_[oRG+J] - TWO*ALPHA*GAMMA + ALPHA*ALPHA*GQ, ONE + ALPHA*ALPHA)
                RCOST = RZ_[oRZ+J]
                if _imod(IBB_[oIBB+J], 2) == 0:
                    RCOST = -RCOST
                if IND_[oIND+J] == 3:
                    if BU_[oBU+J] == BL_[oBL+J]:
                        RCOST = ZERO
                if IND_[oIND+J] == 4:
                    RCOST = -abs(RCOST)
                CNORM = ONE
                if J <= NVARS:
                    CNORM = COLNRM_[oCOLNRM+J]
                if RCOST + ERDNRM*DULNRM_[oDULNRM]*CNORM < ZERO:
                    NNEGRC = NNEGRC + 1
                J = _imod(J, MRELAS + NVARS) + 1
                if NNEGRC >= NPP or J == JSTRT_[oJSTRT]:
                    JSTRT_[oJSTRT] = J
                    RG_[oRG+abs(IBASIS_[oIBASIS+IENTER])] = GQ/(WP*WP)
                    return
                continue
            _p1 = 20039
        if _p1 == 20039:
            NPR003 = 20074
            _p1 = 30003
            continue
        if _p1 == 20074:
            dcopy(([NVARS + MRELAS], 0), ([ZERO], 0), ([0], 0), _RZ, ([1], 0))
            NNEGRC = 0
            J = JSTRT_[oJSTRT]
            PAGEPL = True
            while True:
                if IBB_[oIBB+J] <= 0:
                    PAGEPL = True
                else:
                    if J <= NVARS:
                        _p4 = 0
                        while True:
                            if _p4 == 0:
                                RZ_[oRZ+J] = COSTS_[oCOSTS+J]*COSTSC
                                if J == 1:
                                    ILOW = NVARS + 5
                                else:
                                    ILOW = IMAT_[oIMAT+J+3] + 1
                                if PAGEPL:
                                    IL1 = idloc(([ILOW], 0), _AMAT, _IMAT)
                                    if IL1 >= LMX - 1:
                                        ILOW = ILOW + 2
                                        IL1 = idloc(([ILOW], 0), _AMAT, _IMAT)
                                    IPAGE = abs(IMAT_[oIMAT+LMX-1])
                                else:
                                    IL1 = IHI + 1
                                IHI = IMAT_[oIMAT+J+4] - (ILOW - IL1)
                                while True:
                                    IU1 = min(LMX - 2, IHI)
                                    if IU1 >= IL1 and _imod(IU1 - IL1, 2) == 0:
                                        RZ_[oRZ+J] = RZ_[oRZ+J] - AMAT_[oAMAT+IL1]*DUALS_[oDUALS+IMAT_[oIMAT+IL1]]
                                        IL1 = IL1 + 1
                                    if not IL1 > IU1:
                                        _r5 = range(IL1, IU1 + 1, 2)
                                        for I_[0] in _r5:
                                            RZ_[oRZ+J] = RZ_[oRZ+J] - AMAT_[oAMAT+I_[0]]*DUALS_[oDUALS+IMAT_[oIMAT+I_[0]]] - AMAT_[oAMAT+I_[0]+1]*DUALS_[oDUALS+IMAT_[oIMAT+I_[0]+1]]
                                        else: I_[0] = _r5.start + len(_r5)*_r5.step
                                        if IHI <= LMX - 2:
                                            _p4 = 20093
                                            _j = 20093
                                            break
                                        IPAGE = IPAGE + 1
                                        KEY = 1
                                        dprwpg(([KEY], 0), ([IPAGE], 0), ([LPG], 0), _AMAT, _IMAT)
                                        IL1 = NVARS + 5
                                        IHI = IHI - LPG
                                        continue
                                    break
                                if _j:
                                    _j = 0; continue
                                _p4 = 20093
                            if _p4 == 20093:
                                PAGEPL = IHI == LMX - 2
                                RZ_[oRZ+J] = RZ_[oRZ+J]*CSC_[oCSC+J]
                            break
                    else:
                        PAGEPL = True
                        SCALR = -ONE
                        if IND_[oIND+J] == 2:
                            SCALR = ONE
                        I_[0] = J - NVARS
                        RZ_[oRZ+J] = -(SCALR*DUALS_[oDUALS+I_[0]])
                RCOST = RZ_[oRZ+J]
                if _imod(IBB_[oIBB+J], 2) == 0:
                    RCOST = -RCOST
                if IND_[oIND+J] == 3:
                    if BU_[oBU+J] == BL_[oBL+J]:
                        RCOST = ZERO
                if IND_[oIND+J] == 4:
                    RCOST = -abs(RCOST)
                CNORM = ONE
                if J <= NVARS:
                    CNORM = COLNRM_[oCOLNRM+J]
                if RCOST + ERDNRM*DULNRM_[oDULNRM]*CNORM < ZERO:
                    NNEGRC = NNEGRC + 1
                J = _imod(J, MRELAS + NVARS) + 1
                if NNEGRC >= NPP or J == JSTRT_[oJSTRT]:
                    JSTRT_[oJSTRT] = J
                    return
                continue
            _p1 = 20029
        if _p1 == 20029:
            NPR003 = 20109
            _p1 = 30003
            continue
        if _p1 == 20109:
            return
        if _p1 == 30001:
            if IBAS <= NVARS:
                I_[0] = 0
                while True:
                    dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([IBAS], 0))
                    if not I_[0] <= 0:
                        RHS_[oRHS+I_[0]] = RHS_[oRHS+I_[0]] - SCALR*AIJ_[0]*CSC_[oCSC+IBAS]
                        continue
                    break
            else:
                I_[0] = IBAS - NVARS
                if IND_[oIND+IBAS] == 2:
                    RHS_[oRHS+I_[0]] = RHS_[oRHS+I_[0]] - SCALR
                else:
                    RHS_[oRHS+I_[0]] = RHS_[oRHS+I_[0]] + SCALR
            RHSNRM_[oRHSNRM] = max(RHSNRM_[oRHSNRM], dasum(_MRELAS, _RHS, ([1], 0)))
            _p1 = NPR001
            continue
            _p1 = 30002
        if _p1 == 30002:
            dcopy(_MRELAS, _RHS, ([1], 0), _WW, ([1], 0))
            TRANS = False
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
            dcopy(_MRELAS, _WW, ([1], 0), _RPRIM, ([1], 0))
            RPRNRM_[oRPRNRM] = dasum(_MRELAS, _RPRIM, ([1], 0))
            _p1 = 20038
            continue
        if _p1 == 30003:
            I_[0] = 1
            N20121 = MRELAS
            _p1 = 20122
            continue
        if _p1 == 20121:
            I_[0] = I_[0] + 1
            _p1 = 20122
        if _p1 == 20122:
            if not N20121 - I_[0] < 0:
                J = IBASIS_[oIBASIS+I_[0]]
                if J <= NVARS:
                    DUALS_[oDUALS+I_[0]] = COSTSC*COSTS_[oCOSTS+J]*CSC_[oCSC+J] + XLAMDA*PRIMAL_[oPRIMAL+I_[0] + NVARS]
                else:
                    DUALS_[oDUALS+I_[0]] = XLAMDA*PRIMAL_[oPRIMAL+I_[0] + NVARS]
                _p1 = 20121
                continue
            TRANS = True
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _DUALS, ([TRANS], 0))
            DULNRM_[oDULNRM] = dasum(_MRELAS, _DUALS, ([1], 0))
            _p1 = NPR003
            continue
        break
