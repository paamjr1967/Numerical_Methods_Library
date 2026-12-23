from .._rt import _common, _imod, _io, _pad
from .dasum import dasum
from .dcopy import dcopy
from .ddot import ddot
from .dpincw import dpincw
from .dpinit import dpinit
from .dpintm import dpintm
from .dplpce import dplpce
from .dplpdm import dplpdm
from .dplpfe import dplpfe
from .dplpfl import dplpfl
from .dplpmu import dplpmu
from .dplpup import dplpup
from .dpnnzr import dpnnzr
from .dpopt import dpopt
from .dprwpg import dprwpg
from .dvout import dvout
from .ivout import ivout
from .la05bd import la05bd
from .sclosm import sclosm
from .xermsg import xermsg

C_LA05DD = _common('LA05DD', 7)

def dplpmn(_DUSRMT, _MRELAS, _NVARS, _COSTS, _PRGOPT, _DATTRV, _BL, _BU, _IND, _INFO, _PRIMAL, _DUALS, _AMAT, _CSC, _COLNRM, _ERD, _ERP, _BASMAT, _WR, _RZ, _RG, _RPRIM, _RHS, _WW, _LMX, _LBM, _IBASIS, _IBB, _IMAT, _IBRC, _IPR, _IWR):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    INFO_, oINFO = _INFO
    LMX = _LMX[0][_LMX[1]]
    LBM = _LBM[0][_LBM[1]]
    AIJ_ = [0.0]
    ANORM_ = [0.0]
    DIRNRM_ = [0.0]
    DULNRM_ = [0.0]
    ERDNRM_ = [0.0]
    GG_ = [0.0]
    RHSNRM_ = [0.0]
    RPRNRM_ = [0.0]
    THETA_ = [0.0]
    UU_ = [0.0]
    XLAMDA_ = [0.0]
    FINITE_ = [False]
    FOUND_ = [False]
    REDBAS_ = [False]
    SINGLR_ = [False]
    ZEROLV_ = [False]
    JSTRT_ = [0]
    NREDC_ = [0]
    I_ = [0]
    IPLACE_ = [0]
    IENTER_ = [0]
    K_ = [0]
    ILEAVE_ = [0]
    FACTOR = ONE = RESNRM = RZJ = SCALR = SCOSTS = SIZE = UPBND = XVAL = ZERO = 0.0
    UNBND = FEAS = TRANS = False
    XERN1 = XERN2 = '        '
    LPG = IOPT = NPR004 = NERR = NPR005 = NPR006 = NPR007 = NPR008 = ITLP = NPR009 = NPR010 = N20046 = 0
    NPR011 = N20058 = NX0066 = J = N20080 = NX0091 = NPR012 = N20098 = NX0106 = N20119 = NPR013 = NPR014 = 0
    NPR015 = LPR = KEY = IPAGE = NP = LPR1 = NPARM = N20172 = NTRIES = N20206 = IBAS = N20247 = 0
    N20252 = N20271 = N20276 = N20283 = N20290 = 0
    EQ1 = [False]*8
    EQ2 = [0]*8
    EQ3 = [0.0]*7
    COSTS_, oCOSTS_ = _COSTS
    oCOSTS = oCOSTS_ - 1
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    DATTRV_, oDATTRV_ = _DATTRV
    oDATTRV = oDATTRV_ - 1
    BL_, oBL_ = _BL
    oBL = oBL_ - 1
    BU_, oBU_ = _BU
    oBU = oBU_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    PRIMAL_, oPRIMAL_ = _PRIMAL
    oPRIMAL = oPRIMAL_ - 1
    DUALS_, oDUALS_ = _DUALS
    oDUALS = oDUALS_ - 1
    AMAT_, oAMAT_ = _AMAT
    oAMAT = oAMAT_ - 1
    CSC_, oCSC_ = _CSC
    oCSC = oCSC_ - 1
    COLNRM_, oCOLNRM_ = _COLNRM
    oCOLNRM = oCOLNRM_ - 1
    ERD_, oERD_ = _ERD
    oERD = oERD_ - 1
    ERP_, oERP_ = _ERP
    oERP = oERP_ - 1
    BASMAT_, oBASMAT_ = _BASMAT
    oBASMAT = oBASMAT_ - 1
    WR_, oWR_ = _WR
    oWR = oWR_ - 1
    RZ_, oRZ_ = _RZ
    oRZ = oRZ_ - 1
    RG_, oRG_ = _RG
    oRG = oRG_ - 1
    RPRIM_, oRPRIM_ = _RPRIM
    oRPRIM = oRPRIM_ - 1
    RHS_, oRHS_ = _RHS
    oRHS = oRHS_ - 1
    WW_, oWW_ = _WW
    oWW = oWW_ - 1
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    IBB_, oIBB_ = _IBB
    oIBB = oIBB_ - 1
    IMAT_, oIMAT_ = _IMAT
    oIMAT = oIMAT_ - 1
    IBRC_, oIBRC_ = _IBRC
    s1IBRC = LBM
    oIBRC = oIBRC_ - s1IBRC - 1
    IPR_, oIPR_ = _IPR
    oIPR = oIPR_ - 1
    IWR_, oIWR_ = _IWR
    oIWR = oIWR_ - 1
    RDUM = [0.0]
    IDUM = [0]
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            C_LA05DD[1] = 0
            ZERO = 0.0
            ONE = 1.0
            FACTOR = 0.01
            LPG = LMX - (NVARS + 4)
            IOPT = 1
            INFO_[oINFO] = 0
            UNBND = False
            JSTRT_[0] = 1
            dpopt(_PRGOPT, _MRELAS, _NVARS, _INFO, _CSC, _IBASIS, (EQ3, 0), (EQ2, 0), (EQ1, 0))
            if INFO_[oINFO] < 0:
                _p1 = 30001
                continue
            if not EQ1[0]:
                _p1 = 20003
                continue
            _p1 = 30002
            continue
        if _p1 == 20006:
            _p1 = 20004
            continue
        if _p1 == 20003:
            dpintm(_MRELAS, _NVARS, _AMAT, _IMAT, _LMX, (EQ2, 1))
            _p1 = 20004
        if _p1 == 20004:
            dplpup(_DUSRMT, _MRELAS, _NVARS, _PRGOPT, _DATTRV, _BL, _BU, _IND, _INFO, _AMAT, _IMAT, (EQ1, 2), (EQ3, 1), (EQ3, 2))
            if INFO_[oINFO] < 0:
                _p1 = 30001
                continue
            if not EQ2[4] >= 1:
                _p1 = 20008
                continue
            _p1 = 30003
            continue
        if _p1 == 20011:
            _p1 = 20008
        if _p1 == 20008:
            dpinit(_MRELAS, _NVARS, _COSTS, _BL, _BU, _IND, _PRIMAL, _INFO, _AMAT, _CSC, (EQ3, 3), _COLNRM, (XLAMDA_, 0), (ANORM_, 0), _RHS, (RHSNRM_, 0), _IBASIS, _IBB, _IMAT, (EQ1, 0))
            if INFO_[oINFO] < 0:
                _p1 = 30001
                continue
            NREDC_[0] = 0
            NPR004 = 20013
            _p1 = 30004
            continue
        if _p1 == 20013:
            if SINGLR_[0]:
                NERR = 23
                xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP,  A SINGULAR INITIAL BASIS WAS ENCOUNTERED.'], 0), ([NERR], 0), ([IOPT], 0))
                INFO_[oINFO] = -NERR
                _p1 = 30001
                continue
            NPR005 = 20018
            _p1 = 30005
            continue
        if _p1 == 20018:
            NPR006 = 20019
            _p1 = 30006
            continue
        if _p1 == 20019:
            NPR007 = 20020
            _p1 = 30007
            continue
        if _p1 == 20020:
            if not EQ1[1]:
                _p1 = 20021
                continue
            NPR008 = 20024
            _p1 = 30008
            continue
        if _p1 == 20024:
            if not FEAS:
                NERR = 24
                xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP, AN INFEASIBLE INITIAL BASIS WAS ENCOUNTERED.'], 0), ([NERR], 0), ([IOPT], 0))
                INFO_[oINFO] = -NERR
                _p1 = 30001
                continue
            _p1 = 20021
        if _p1 == 20021:
            ITLP = 0
            NPR009 = 20029
            _p1 = 30009
            continue
        if _p1 == 20029:
            NPR010 = 20030
            _p1 = 30010
            continue
        if _p1 == 20030:
            NPR006 = 20031
            _p1 = 30006
            continue
        if _p1 == 20031:
            NPR008 = 20032
            _p1 = 30008
            continue
        if _p1 == 20032:
            if not not FEAS:
                _p1 = 20033
                continue
            if EQ2[4] >= 2:
                ivout(([0], 0), (IDUM, 0), (["(' ENTER STANDARD PHASE-1')"], 0), (EQ2, 0))
            SCOSTS = EQ3[3]
            EQ3[3] = ZERO
            NPR007 = 20036
            _p1 = 30007
            continue
        if _p1 == 20036:
            NPR009 = 20037
            _p1 = 30009
            continue
        if _p1 == 20037:
            NPR010 = 20038
            _p1 = 30010
            continue
        if _p1 == 20038:
            NPR006 = 20039
            _p1 = 30006
            continue
        if _p1 == 20039:
            NPR008 = 20040
            _p1 = 30008
            continue
        if _p1 == 20040:
            if not FEAS:
                _p1 = 20041
                continue
            if EQ2[4] > 1:
                ivout(([0], 0), (IDUM, 0), (["(' ENTER STANDARD PHASE-2')"], 0), (EQ2, 0))
            XLAMDA_[0] = ZERO
            EQ3[3] = SCOSTS
            NPR009 = 20044
            _p1 = 30009
            continue
        if _p1 == 20044:
            _p1 = 20041
        if _p1 == 20041:
            _p1 = 20034
            continue
        if _p1 == 20033:
            I_[0] = 1
            N20046 = MRELAS
            _p1 = 20047
            continue
        if _p1 == 20046:
            I_[0] = I_[0] + 1
            _p1 = 20047
        if _p1 == 20047:
            if not N20046 - I_[0] < 0:
                if PRIMAL_[oPRIMAL+I_[0] + NVARS] != ZERO:
                    _p1 = 20045
                    continue
                _p1 = 20046
                continue
            _p1 = 20035
            continue
        if _p1 == 20045:
            XLAMDA_[0] = ZERO
            NPR009 = 20050
            _p1 = 30009
            continue
        if _p1 == 20050:
            _p1 = 20034
        if _p1 == 20034:
            _p1 = 20035
        if _p1 == 20035:
            NPR011 = 20051
            _p1 = 30011
            continue
        if _p1 == 20051:
            if FEAS and not UNBND:
                INFO_[oINFO] = 1
            else:
                if not FEAS and not UNBND:
                    NERR = 1
                    xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP, THE PROBLEM APPEARS TO BE INFEASIBLE'], 0), ([NERR], 0), ([IOPT], 0))
                    INFO_[oINFO] = -NERR
                    _p1 = 20053
                    continue
                if FEAS and UNBND:
                    NERR = 2
                    xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP, THE PROBLEM APPEARS TO HAVE NO FINITE SOLUTION.'], 0), ([NERR], 0), ([IOPT], 0))
                    INFO_[oINFO] = -NERR
                    _p1 = 20053
                    continue
                if not FEAS and UNBND:
                    NERR = 3
                    xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP, THE PROBLEM APPEARS TO BE INFEASIBLE AND TO ' + 'HAVE NO FINITE SOLN.'], 0), ([NERR], 0), ([IOPT], 0))
                    INFO_[oINFO] = -NERR
            _p1 = 20053
        if _p1 == 20053:
            if INFO_[oINFO] == -1 or INFO_[oINFO] == -3:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        SIZE = dasum(_NVARS, _PRIMAL, ([1], 0))*ANORM_[0]
                        SIZE = SIZE/dasum(_NVARS, _CSC, ([1], 0))
                        SIZE = SIZE + dasum(_MRELAS, (PRIMAL_, oPRIMAL+NVARS+1), ([1], 0))
                        I_[0] = 1
                        N20058 = NVARS + MRELAS
                        _p2 = 20059
                        continue
                    if _p2 == 20058:
                        I_[0] = I_[0] + 1
                        _p2 = 20059
                    if _p2 == 20059:
                        if not N20058 - I_[0] < 0:
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    NX0066 = IND_[oIND+I_[0]]
                                    if not (NX0066 < 1 or NX0066 > 4):
                                        _p4 = 0
                                        while True:
                                            if _p4 == 0:
                                                _t5 = NX0066
                                                if _t5 == 1:
                                                    _p4 = 20062
                                                    continue
                                                if _t5 == 2:
                                                    _p4 = 20063
                                                    continue
                                                if _t5 == 3:
                                                    _p4 = 20064
                                                    continue
                                                if _t5 == 4:
                                                    _p4 = 20065
                                                    continue
                                                _p4 = 20062
                                            if _p4 == 20062:
                                                if SIZE + abs(PRIMAL_[oPRIMAL+I_[0]] - BL_[oBL+I_[0]])*FACTOR == SIZE:
                                                    _p2 = 20058
                                                    _j = 20058
                                                    break
                                                if PRIMAL_[oPRIMAL+I_[0]] > BL_[oBL+I_[0]]:
                                                    _p2 = 20058
                                                    _j = 20058
                                                    break
                                                IND_[oIND+I_[0]] = -4
                                                _p3 = 20067
                                                _j = 20067
                                                break
                                            if _p4 == 20063:
                                                if SIZE + abs(PRIMAL_[oPRIMAL+I_[0]] - BU_[oBU+I_[0]])*FACTOR == SIZE:
                                                    _p2 = 20058
                                                    _j = 20058
                                                    break
                                                if PRIMAL_[oPRIMAL+I_[0]] < BU_[oBU+I_[0]]:
                                                    _p2 = 20058
                                                    _j = 20058
                                                    break
                                                IND_[oIND+I_[0]] = -4
                                                _p3 = 20067
                                                _j = 20067
                                                break
                                            if _p4 == 20064:
                                                if SIZE + abs(PRIMAL_[oPRIMAL+I_[0]] - BL_[oBL+I_[0]])*FACTOR == SIZE:
                                                    _p2 = 20058
                                                    _j = 20058
                                                    break
                                                if PRIMAL_[oPRIMAL+I_[0]] < BL_[oBL+I_[0]]:
                                                    IND_[oIND+I_[0]] = -4
                                                else:
                                                    if SIZE + abs(PRIMAL_[oPRIMAL+I_[0]] - BU_[oBU+I_[0]])*FACTOR == SIZE:
                                                        _p2 = 20058
                                                        _j = 20058
                                                        break
                                                    if PRIMAL_[oPRIMAL+I_[0]] > BU_[oBU+I_[0]]:
                                                        IND_[oIND+I_[0]] = -4
                                                        _p4 = 20075
                                                        continue
                                                    _p2 = 20058
                                                    _j = 20058
                                                    break
                                                _p4 = 20075
                                            if _p4 == 20075:
                                                _p3 = 20067
                                                _j = 20067
                                                break
                                            if _p4 == 20065:
                                                _p2 = 20058
                                                _j = 20058
                                                break
                                            break
                                        if _j in (20067,):
                                            _j = 0; continue
                                        if _j: break
                                    _p3 = 20067
                                if _p3 == 20067:
                                    _p2 = 20058
                                    _j = 20058
                                    break
                                break
                            if _j:
                                _j = 0; continue
                    break
            if INFO_[oINFO] == -2 or INFO_[oINFO] == -3:
                _p6 = 0
                while True:
                    if _p6 == 0:
                        J = 1
                        N20080 = NVARS
                        _p6 = 20081
                        continue
                    if _p6 == 20080:
                        J = J + 1
                        _p6 = 20081
                    if _p6 == 20081:
                        if not N20080 - J < 0:
                            if IBB_[oIBB+J] == 0:
                                _p7 = 0
                                while True:
                                    if _p7 == 0:
                                        NX0091 = IND_[oIND+J]
                                        if not (NX0091 < 1 or NX0091 > 4):
                                            _p8 = 0
                                            while True:
                                                if _p8 == 0:
                                                    _t9 = NX0091
                                                    if _t9 == 1:
                                                        _p8 = 20087
                                                        continue
                                                    if _t9 == 2:
                                                        _p8 = 20088
                                                        continue
                                                    if _t9 == 3:
                                                        _p8 = 20089
                                                        continue
                                                    if _t9 == 4:
                                                        _p8 = 20090
                                                        continue
                                                    _p8 = 20087
                                                if _p8 == 20087:
                                                    BU_[oBU+J] = BL_[oBL+J]
                                                    IND_[oIND+J] = -3
                                                    _p7 = 20092
                                                    _j = 20092
                                                    break
                                                if _p8 == 20088:
                                                    BL_[oBL+J] = BU_[oBU+J]
                                                    IND_[oIND+J] = -3
                                                    _p7 = 20092
                                                    _j = 20092
                                                    break
                                                if _p8 == 20089:
                                                    _p6 = 20080
                                                    _j = 20080
                                                    break
                                                if _p8 == 20090:
                                                    BL_[oBL+J] = ZERO
                                                    BU_[oBU+J] = ZERO
                                                    IND_[oIND+J] = -3
                                                break
                                            if _j in (20092,):
                                                _j = 0; continue
                                            if _j: break
                                        _p7 = 20092
                                    if _p7 == 20092:
                                        pass
                                    break
                                if _j:
                                    _j = 0; continue
                            _p6 = 20080
                            continue
                    break
            if not EQ2[4] >= 1:
                _p1 = 20093
                continue
            NPR012 = 20096
            _p1 = 30012
            continue
        if _p1 == 20096:
            _p1 = 20093
        if _p1 == 20093:
            _p1 = 30001
            continue
        if _p1 == 30010:
            RHS_[oRHS+1] = ZERO
            dcopy(_MRELAS, _RHS, ([0], 0), _RHS, ([1], 0))
            J = 1
            N20098 = NVARS + MRELAS
            _p1 = 20099
            continue
        if _p1 == 20098:
            J = J + 1
            _p1 = 20099
        if _p1 == 20099:
            if not N20098 - J < 0:
                _p10 = 0
                while True:
                    if _p10 == 0:
                        NX0106 = IND_[oIND+J]
                        if not (NX0106 < 1 or NX0106 > 4):
                            _p11 = 0
                            while True:
                                if _p11 == 0:
                                    _t12 = NX0106
                                    if _t12 == 1:
                                        _p11 = 20102
                                        continue
                                    if _t12 == 2:
                                        _p11 = 20103
                                        continue
                                    if _t12 == 3:
                                        _p11 = 20104
                                        continue
                                    if _t12 == 4:
                                        _p11 = 20105
                                        continue
                                    _p11 = 20102
                                if _p11 == 20102:
                                    SCALR = -BL_[oBL+J]
                                    _p10 = 20107
                                    _j = 20107
                                    break
                                if _p11 == 20103:
                                    SCALR = -BU_[oBU+J]
                                    _p10 = 20107
                                    _j = 20107
                                    break
                                if _p11 == 20104:
                                    SCALR = -BL_[oBL+J]
                                    _p10 = 20107
                                    _j = 20107
                                    break
                                if _p11 == 20105:
                                    SCALR = ZERO
                                break
                            if _j:
                                _j = 0; continue
                        _p10 = 20107
                    if _p10 == 20107:
                        if SCALR != ZERO:
                            if J <= NVARS:
                                I_[0] = 0
                                while True:
                                    dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                                    if not I_[0] <= 0:
                                        RHS_[oRHS+I_[0]] = RHS_[oRHS+I_[0]] + AIJ_[0]*SCALR
                                        continue
                                    break
                            else:
                                RHS_[oRHS+J - NVARS] = RHS_[oRHS+J - NVARS] - SCALR
                        _p1 = 20098
                        _j = 20098
                        break
                    break
                if _j:
                    _j = 0; continue
            J = 1
            N20119 = NVARS + MRELAS
            _p1 = 20120
            continue
        if _p1 == 20119:
            J = J + 1
            _p1 = 20120
        if _p1 == 20120:
            if not N20119 - J < 0:
                SCALR = ZERO
                if IND_[oIND+J] == 3 and _imod(IBB_[oIBB+J], 2) == 0:
                    SCALR = BU_[oBU+J] - BL_[oBL+J]
                if SCALR != ZERO:
                    if J <= NVARS:
                        I_[0] = 0
                        while True:
                            dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                            if not I_[0] <= 0:
                                RHS_[oRHS+I_[0]] = RHS_[oRHS+I_[0]] - AIJ_[0]*SCALR
                                continue
                            break
                    else:
                        RHS_[oRHS+J - NVARS] = RHS_[oRHS+J - NVARS] + SCALR
                _p1 = 20119
                continue
            _p1 = NPR010
            continue
            _p1 = 30009
        if _p1 == 30009:
            NPR013 = 20134
            _p1 = 30013
            continue
        if _p1 == 20134:
            NPR014 = 20135
            _p1 = 30014
            continue
        if _p1 == 20135:
            if EQ2[4] > 2:
                dvout(_MRELAS, _DUALS, (["(' BASIC (INTERNAL) DUAL SOLN.')"], 0), (EQ2, 0))
                dvout(([NVARS + MRELAS], 0), _RZ, (["(' REDUCED COSTS')"], 0), (EQ2, 0))
            _p1 = 20139
        if _p1 == 20139:
            NPR015 = 20141
            _p1 = 30015
            continue
        if _p1 == 20141:
            if not not FOUND_[0]:
                _p1 = 20142
                continue
            _p1 = 30016
            continue
        if _p1 == 20145:
            _p1 = 20142
        if _p1 == 20142:
            if not FOUND_[0]:
                _p1 = 20146
                continue
            if EQ2[4] >= 3:
                dvout(_MRELAS, _WW, (["(' SEARCH DIRECTION')"], 0), (EQ2, 0))
            _p1 = 30017
            continue
        if _p1 == 20149:
            if not FINITE_[0]:
                _p1 = 20150
                continue
            _p1 = 30018
            continue
        if _p1 == 20153:
            NPR005 = 20154
            _p1 = 30005
            continue
        if _p1 == 20154:
            _p1 = 20151
            continue
        if _p1 == 20150:
            UNBND = True
            IBB_[oIBB+IBASIS_[oIBASIS+IENTER_[0]]] = 0
            _p1 = 20151
        if _p1 == 20151:
            _p1 = 20147
            continue
        if _p1 == 20146:
            _p1 = 20140
            continue
        if _p1 == 20147:
            ITLP = ITLP + 1
            _p1 = 30019
            continue
        if _p1 == 20155:
            _p1 = 20139
            continue
        if _p1 == 20140:
            _p1 = NPR009
            continue
            _p1 = 30002
        if _p1 == 30002:
            LPR = NVARS + 4
            _io.rewind(EQ2[2])
            _rd13 = _io.read(EQ2[2], None)
            for I_[0] in range(1, LPR + 1):
                AMAT_[oAMAT+I_[0]] = _rd13.next('D')
            for I_[0] in range(1, LPR + 1):
                IMAT_[oIMAT+I_[0]] = _rd13.next('I')
            KEY = 2
            IPAGE = 1
            _p1 = 20157
            continue
        if _p1 == 20156:
            if NP < 0:
                _p1 = 20158
                continue
            _p1 = 20157
        if _p1 == 20157:
            LPR1 = LPR + 1
            _rd14 = _io.read(EQ2[2], None)
            for I_[0] in range(LPR1, LMX + 1):
                AMAT_[oAMAT+I_[0]] = _rd14.next('D')
            for I_[0] in range(LPR1, LMX + 1):
                IMAT_[oIMAT+I_[0]] = _rd14.next('I')
            dprwpg(([KEY], 0), ([IPAGE], 0), ([LPG], 0), _AMAT, _IMAT)
            NP = IMAT_[oIMAT+LMX-1]
            IPAGE = IPAGE + 1
            _p1 = 20156
            continue
        if _p1 == 20158:
            NPARM = NVARS + MRELAS
            _rd15 = _io.read(EQ2[2], None)
            for I_[0] in range(1, NPARM + 1):
                IBASIS_[oIBASIS+I_[0]] = _rd15.next('I')
            _io.rewind(EQ2[2])
            _p1 = 20006
            continue
        if _p1 == 30020:
            if AMAT_[oAMAT+LMX] == ONE:
                AMAT_[oAMAT+LMX] = ZERO
                KEY = 2
                IPAGE = abs(IMAT_[oIMAT+LMX-1])
                dprwpg(([KEY], 0), ([IPAGE], 0), ([LPG], 0), _AMAT, _IMAT)
            KEY = int(AMAT_[oAMAT+4])
            AMAT_[oAMAT+4] = ZERO
            LPR = NVARS + 4
            _io.write(EQ2[2], None, [*[_x for I_i in range(1, LPR + 1) for _x in [AMAT_[oAMAT+I_i]]], *[_x for I_i in range(1, LPR + 1) for _x in [IMAT_[oIMAT+I_i]]]])
            AMAT_[oAMAT+4] = float(KEY)
            IPAGE = 1
            KEY = 1
            _p1 = 20163
            continue
        if _p1 == 20162:
            if NP < 0:
                _p1 = 20164
                continue
            _p1 = 20163
        if _p1 == 20163:
            dprwpg(([KEY], 0), ([IPAGE], 0), ([LPG], 0), _AMAT, _IMAT)
            LPR1 = LPR + 1
            _io.write(EQ2[2], None, [*[_x for I_i in range(LPR1, LMX + 1) for _x in [AMAT_[oAMAT+I_i]]], *[_x for I_i in range(LPR1, LMX + 1) for _x in [IMAT_[oIMAT+I_i]]]])
            NP = IMAT_[oIMAT+LMX-1]
            IPAGE = IPAGE + 1
            _p1 = 20162
            continue
        if _p1 == 20164:
            NPARM = NVARS + MRELAS
            _io.write(EQ2[2], None, [*[_x for I_i in range(1, NPARM + 1) for _x in [IBASIS_[oIBASIS+I_i]]]])
            _io.endfile(EQ2[2])
            _p1 = 20317
            continue
        if _p1 == 30004:
            if EQ2[4] >= 2:
                ivout(_MRELAS, _IBASIS, (["(' SUBSCRIPTS OF BASIC VARIABLES DURING REDECOMPOSITION')"], 0), (EQ2, 0))
            UU_[0] = 0.1
            dplpdm(_MRELAS, _NVARS, _LMX, _LBM, (NREDC_, 0), _INFO, ([IOPT], 0), _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, (ANORM_, 0), (EQ3, 0), (UU_, 0), (GG_, 0), _AMAT, _BASMAT, _CSC, _WR, (SINGLR_, 0), (REDBAS_, 0))
            if INFO_[oINFO] < 0:
                _p1 = 30001
                continue
            _p1 = NPR004
            continue
            _p1 = 30007
        if _p1 == 30007:
            PRIMAL_[oPRIMAL+NVARS+1] = ZERO
            dcopy(_MRELAS, (PRIMAL_, oPRIMAL+NVARS+1), ([0], 0), (PRIMAL_, oPRIMAL+NVARS+1), ([1], 0))
            I_[0] = 1
            N20172 = MRELAS
            _p1 = 20173
            continue
        if _p1 == 20172:
            I_[0] = I_[0] + 1
            _p1 = 20173
        if _p1 == 20173:
            if not N20172 - I_[0] < 0:
                J = IBASIS_[oIBASIS+I_[0]]
                if IND_[oIND+J] != 4:
                    if RPRIM_[oRPRIM+I_[0]] < ZERO:
                        PRIMAL_[oPRIMAL+I_[0] + NVARS] = -ONE
                    else:
                        if IND_[oIND+J] == 3:
                            UPBND = BU_[oBU+J] - BL_[oBL+J]
                            if J <= NVARS:
                                UPBND = UPBND/CSC_[oCSC+J]
                            if RPRIM_[oRPRIM+I_[0]] > UPBND:
                                RPRIM_[oRPRIM+I_[0]] = RPRIM_[oRPRIM+I_[0]] - UPBND
                                if J <= NVARS:
                                    K_[0] = 0
                                    while True:
                                        dpnnzr((K_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                                        if not K_[0] <= 0:
                                            RHS_[oRHS+K_[0]] = RHS_[oRHS+K_[0]] - UPBND*AIJ_[0]*CSC_[oCSC+J]
                                            continue
                                        break
                                else:
                                    RHS_[oRHS+J - NVARS] = RHS_[oRHS+J - NVARS] + UPBND
                                PRIMAL_[oPRIMAL+I_[0] + NVARS] = ONE
                _p1 = 20172
                continue
            _p1 = NPR007
            continue
            _p1 = 30005
        if _p1 == 30005:
            NTRIES = 1
            _p1 = 20195
            continue
        if _p1 == 20194:
            NTRIES = NTRIES + 1
            _p1 = 20195
        if _p1 == 20195:
            if 2 - NTRIES < 0:
                _p1 = 20196
                continue
            dplpce(_MRELAS, _NVARS, _LMX, _LBM, ([ITLP], 0), (EQ2, 5), _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, (ERDNRM_, 0), (EQ3, 0), (EQ3, 5), (GG_, 0), _AMAT, _BASMAT, _CSC, _WR, _WW, _PRIMAL, _ERD, _ERP, (SINGLR_, 0), (REDBAS_, 0))
            if not SINGLR_[0]:
                if EQ2[4] >= 3:
                    dvout(_MRELAS, _ERP, (["(' EST. ERROR IN PRIMAL COMPS.')"], 0), (EQ2, 0))
                    dvout(_MRELAS, _ERD, (["(' EST. ERROR IN DUAL COMPS.')"], 0), (EQ2, 0))
                _p1 = 20193
                continue
            if NTRIES == 2:
                _p1 = 20197
                continue
            NPR004 = 20204
            _p1 = 30004
            continue
        if _p1 == 20204:
            _p1 = 20194
            continue
        if _p1 == 20196:
            _p1 = 20197
        if _p1 == 20197:
            NERR = 26
            xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP, MOVED TO A SINGULAR POINT. THIS SHOULD NOT HAPPEN.'], 0), ([NERR], 0), ([IOPT], 0))
            INFO_[oINFO] = -NERR
            _p1 = 30001
            continue
        if _p1 == 20193:
            _p1 = NPR005
            continue
            _p1 = 30008
        if _p1 == 30008:
            dcopy(_MRELAS, _RHS, ([1], 0), _WW, ([1], 0))
            J = 1
            N20206 = MRELAS
            _p1 = 20207
            continue
        if _p1 == 20206:
            J = J + 1
            _p1 = 20207
        if _p1 == 20207:
            if not N20206 - J < 0:
                IBAS = IBASIS_[oIBASIS+J]
                XVAL = RPRIM_[oRPRIM+J]
                if IND_[oIND+IBAS] <= 3:
                    XVAL = max(ZERO, XVAL)
                if IND_[oIND+IBAS] == 3:
                    UPBND = BU_[oBU+IBAS] - BL_[oBL+IBAS]
                    if IBAS <= NVARS:
                        UPBND = UPBND/CSC_[oCSC+IBAS]
                    XVAL = min(UPBND, XVAL)
                if XVAL != ZERO:
                    if IBAS <= NVARS:
                        I_[0] = 0
                        while True:
                            dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([IBAS], 0))
                            if not I_[0] <= 0:
                                WW_[oWW+I_[0]] = WW_[oWW+I_[0]] - XVAL*AIJ_[0]*CSC_[oCSC+IBAS]
                                continue
                            break
                    else:
                        if IND_[oIND+IBAS] == 2:
                            WW_[oWW+IBAS - NVARS] = WW_[oWW+IBAS - NVARS] - XVAL
                        else:
                            WW_[oWW+IBAS - NVARS] = WW_[oWW+IBAS - NVARS] + XVAL
                _p1 = 20206
                continue
            RESNRM = dasum(_MRELAS, _WW, ([1], 0))
            FEAS = RESNRM <= EQ3[4]*(RPRNRM_[0]*ANORM_[0] + RHSNRM_[0])
            if not FEAS:
                FEAS = RESNRM <= EQ3[6]
            if FEAS:
                PRIMAL_[oPRIMAL+NVARS+1] = ZERO
                dcopy(_MRELAS, (PRIMAL_, oPRIMAL+NVARS+1), ([0], 0), (PRIMAL_, oPRIMAL+NVARS+1), ([1], 0))
            _p1 = NPR008
            continue
            _p1 = 30014
        if _p1 == 30014:
            dpincw(_MRELAS, _NVARS, _LMX, _LBM, (EQ2, 6), (JSTRT_, 0), _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, (EQ3, 3), (GG_, 0), (ERDNRM_, 0), (DULNRM_, 0), _AMAT, _BASMAT, _CSC, _WR, _WW, _RZ, _RG, _COSTS, _COLNRM, _DUALS, (EQ1, 7))
            _p1 = NPR014
            continue
            _p1 = 30019
        if _p1 == 30019:
            if not ITLP > EQ2[3]:
                _p1 = 20230
                continue
            NERR = 25
            NPR011 = 20233
            _p1 = 30011
            continue
        if _p1 == 20233:
            if not EQ2[4] >= 1:
                _p1 = 20234
                continue
            NPR012 = 20237
            _p1 = 30012
            continue
        if _p1 == 20237:
            _p1 = 20234
        if _p1 == 20234:
            IDUM[0] = 0
            if EQ1[3]:
                IDUM[0] = EQ2[2]
            XERN1 = _pad(_io.sformat('(I8)', [EQ2[3]]), 8)
            XERN2 = _pad(_io.sformat('(I8)', [IDUM[0]]), 8)
            xermsg((['SLATEC'], 0), (['DPLPMN'], 0), (['IN DSPLP, MAX ITERATIONS = ' + XERN1 + ' TAKEN.  UP-TO-DATE RESULTS SAVED ON FILE NO. ' + XERN2 + '.   IF FILE NO. = 0, NO SAVE.'], 0), ([NERR], 0), ([IOPT], 0))
            INFO_[oINFO] = -NERR
            _p1 = 30001
            continue
        if _p1 == 20230:
            _p1 = 20155
            continue
        if _p1 == 30016:
            if not not REDBAS_[0]:
                _p1 = 20239
                continue
            NPR004 = 20242
            _p1 = 30004
            continue
        if _p1 == 20242:
            NPR005 = 20243
            _p1 = 30005
            continue
        if _p1 == 20243:
            NPR006 = 20244
            _p1 = 30006
            continue
        if _p1 == 20244:
            NPR013 = 20245
            _p1 = 30013
            continue
        if _p1 == 20245:
            NPR014 = 20246
            _p1 = 30014
            continue
        if _p1 == 20246:
            _p1 = 20239
        if _p1 == 20239:
            I_[0] = MRELAS + 1
            N20247 = MRELAS + NVARS
            _p1 = 20248
            continue
        if _p1 == 20247:
            I_[0] = I_[0] + 1
            _p1 = 20248
        if _p1 == 20248:
            if not N20247 - I_[0] < 0:
                IBASIS_[oIBASIS+I_[0]] = abs(IBASIS_[oIBASIS+I_[0]])
                _p1 = 20247
                continue
            NPR015 = 20251
            _p1 = 30015
            continue
        if _p1 == 20251:
            _p1 = 20145
            continue
        if _p1 == 30006:
            dcopy(_MRELAS, _RHS, ([1], 0), _WW, ([1], 0))
            TRANS = False
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, (GG_, 0), _WW, ([TRANS], 0))
            dcopy(_MRELAS, _WW, ([1], 0), _RPRIM, ([1], 0))
            RPRNRM_[0] = dasum(_MRELAS, _RPRIM, ([1], 0))
            _p1 = NPR006
            continue
            _p1 = 30013
        if _p1 == 30013:
            I_[0] = 1
            N20252 = MRELAS
            _p1 = 20253
            continue
        if _p1 == 20252:
            I_[0] = I_[0] + 1
            _p1 = 20253
        if _p1 == 20253:
            if not N20252 - I_[0] < 0:
                J = IBASIS_[oIBASIS+I_[0]]
                if J <= NVARS:
                    DUALS_[oDUALS+I_[0]] = EQ3[3]*COSTS_[oCOSTS+J]*CSC_[oCSC+J] + XLAMDA_[0]*PRIMAL_[oPRIMAL+I_[0] + NVARS]
                else:
                    DUALS_[oDUALS+I_[0]] = XLAMDA_[0]*PRIMAL_[oPRIMAL+I_[0] + NVARS]
                _p1 = 20252
                continue
            TRANS = True
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, (GG_, 0), _DUALS, ([TRANS], 0))
            DULNRM_[0] = dasum(_MRELAS, _DUALS, ([1], 0))
            _p1 = NPR013
            continue
            _p1 = 30015
        if _p1 == 30015:
            dplpfe(_MRELAS, _NVARS, _LMX, _LBM, (IENTER_, 0), _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, (ERDNRM_, 0), (EQ3, 0), (GG_, 0), (DULNRM_, 0), (DIRNRM_, 0), _AMAT, _BASMAT, _CSC, _WR, _WW, _BL, _BU, _RZ, _RG, _COLNRM, _DUALS, (FOUND_, 0))
            _p1 = NPR015
            continue
            _p1 = 30017
        if _p1 == 30017:
            dplpfl(_MRELAS, _NVARS, (IENTER_, 0), (ILEAVE_, 0), _IBASIS, _IND, _IBB, (THETA_, 0), (DIRNRM_, 0), (RPRNRM_, 0), _CSC, _WW, _BL, _BU, _ERP, _RPRIM, _PRIMAL, (FINITE_, 0), (ZEROLV_, 0))
            _p1 = 20149
            continue
        if _p1 == 30018:
            dplpmu(_MRELAS, _NVARS, _LMX, _LBM, (NREDC_, 0), _INFO, (IENTER_, 0), (ILEAVE_, 0), ([IOPT], 0), (EQ2, 6), (JSTRT_, 0), _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, (ANORM_, 0), (EQ3, 0), (UU_, 0), (GG_, 0), (RPRNRM_, 0), (ERDNRM_, 0), (DULNRM_, 0), (THETA_, 0), (EQ3, 3), (XLAMDA_, 0), (RHSNRM_, 0), _AMAT, _BASMAT, _CSC, _WR, _RPRIM, _WW, _BU, _BL, _RHS, _ERD, _ERP, _RZ, _RG, _COLNRM, _COSTS, _PRIMAL, _DUALS, (SINGLR_, 0), (REDBAS_, 0), (ZEROLV_, 0), (EQ1, 7))
            if INFO_[oINFO] == -26:
                _p1 = 30001
                continue
            if not EQ2[4] >= 2:
                _p1 = 20263
                continue
            _p1 = 30021
            continue
        if _p1 == 20266:
            _p1 = 20263
        if _p1 == 20263:
            _p1 = 20153
            continue
        if _p1 == 30011:
            NPR013 = 20267
            _p1 = 30013
            continue
        if _p1 == 20267:
            if EQ3[3] != ZERO:
                _p16 = 0
                while True:
                    if _p16 == 0:
                        I_[0] = 1
                        N20271 = MRELAS
                        _p16 = 20272
                        continue
                    if _p16 == 20271:
                        I_[0] = I_[0] + 1
                        _p16 = 20272
                    if _p16 == 20272:
                        if not N20271 - I_[0] < 0:
                            DUALS_[oDUALS+I_[0]] = DUALS_[oDUALS+I_[0]]/EQ3[3]
                            _p16 = 20271
                            continue
                    break
            NPR006 = 20275
            _p1 = 30006
            continue
        if _p1 == 20275:
            I_[0] = 1
            N20276 = MRELAS
            _p1 = 20277
            continue
        if _p1 == 20276:
            I_[0] = I_[0] + 1
            _p1 = 20277
        if _p1 == 20277:
            if not N20276 - I_[0] < 0:
                J = IBASIS_[oIBASIS+I_[0]]
                if J <= NVARS:
                    SCALR = CSC_[oCSC+J]
                    if IND_[oIND+J] == 2:
                        SCALR = -SCALR
                    RPRIM_[oRPRIM+I_[0]] = RPRIM_[oRPRIM+I_[0]]*SCALR
                _p1 = 20276
                continue
            PRIMAL_[oPRIMAL+1] = ZERO
            dcopy(([NVARS + MRELAS], 0), _PRIMAL, ([0], 0), _PRIMAL, ([1], 0))
            J = 1
            N20283 = NVARS + MRELAS
            _p1 = 20284
            continue
        if _p1 == 20283:
            J = J + 1
            _p1 = 20284
        if _p1 == 20284:
            if not N20283 - J < 0:
                IBAS = abs(IBASIS_[oIBASIS+J])
                XVAL = ZERO
                if J <= MRELAS:
                    XVAL = RPRIM_[oRPRIM+J]
                if IND_[oIND+IBAS] == 1:
                    XVAL = XVAL + BL_[oBL+IBAS]
                if IND_[oIND+IBAS] == 2:
                    XVAL = BU_[oBU+IBAS] - XVAL
                if IND_[oIND+IBAS] == 3:
                    if _imod(IBB_[oIBB+IBAS], 2) == 0:
                        XVAL = BU_[oBU+IBAS] - BL_[oBL+IBAS] - XVAL
                    XVAL = XVAL + BL_[oBL+IBAS]
                PRIMAL_[oPRIMAL+IBAS] = XVAL
                _p1 = 20283
                continue
            J = 1
            N20290 = NVARS
            _p1 = 20291
            continue
        if _p1 == 20290:
            J = J + 1
            _p1 = 20291
        if _p1 == 20291:
            if not N20290 - J < 0:
                RZJ = ZERO
                if IBB_[oIBB+J] > ZERO and IND_[oIND+J] != 4:
                    RZJ = COSTS_[oCOSTS+J]
                    I_[0] = 0
                    while True:
                        dpnnzr((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, ([J], 0))
                        if not I_[0] <= 0:
                            RZJ = RZJ - AIJ_[0]*DUALS_[oDUALS+I_[0]]
                            continue
                        break
                DUALS_[oDUALS+MRELAS + J] = RZJ
                _p1 = 20290
                continue
            _p1 = NPR011
            continue
            _p1 = 30003
        if _p1 == 30003:
            IDUM[0] = MRELAS
            ivout(([1], 0), (IDUM, 0), (["('1NUM. OF DEPENDENT VARS., MRELAS')"], 0), (EQ2, 0))
            IDUM[0] = NVARS
            ivout(([1], 0), (IDUM, 0), (["(' NUM. OF INDEPENDENT VARS., NVARS')"], 0), (EQ2, 0))
            ivout(([1], 0), (IDUM, 0), (["(' DIMENSION OF COSTS(*)=')"], 0), (EQ2, 0))
            IDUM[0] = NVARS + MRELAS
            ivout(([1], 0), (IDUM, 0), (["(' DIMENSIONS OF BL(*),BU(*),IND(*)'        /' PRIMAL(*),DUALS(*) =')"], 0), (EQ2, 0))
            ivout(([1], 0), (IDUM, 0), (["(' DIMENSION OF IBASIS(*)=')"], 0), (EQ2, 0))
            IDUM[0] = EQ2[7] + 1
            ivout(([1], 0), (IDUM, 0), (["(' DIMENSION OF PRGOPT(*)=')"], 0), (EQ2, 0))
            ivout(([0], 0), (IDUM, 0), (["(' 1-NVARS=INDEPENDENT VARIABLE INDICES.'/                     ' (NVARS+1)-(NVARS+MRELAS)=DEPENDENT VARIABLE INDICES.'/        ' CONSTRAINT INDICATORS ARE 1-4 AND MEAN')"], 0), (EQ2, 0))
            ivout(([0], 0), (IDUM, 0), (["(' 1=VARIABLE HAS ONLY LOWER BOUND.'/                          ' 2=VARIABLE HAS ONLY UPPER BOUND.'/                            ' 3=VARIABLE HAS BOTH BOUNDS.'/                                 ' 4=VARIABLE HAS NO BOUNDS, IT IS FREE.')"], 0), (EQ2, 0))
            dvout(_NVARS, _COSTS, (["(' ARRAY OF COSTS')"], 0), (EQ2, 0))
            ivout(([NVARS + MRELAS], 0), _IND, (["(' CONSTRAINT INDICATORS')"], 0), (EQ2, 0))
            dvout(([NVARS + MRELAS], 0), _BL, (["(' LOWER BOUNDS FOR VARIABLES  (IGNORE UNUSED ENTRIES.)')"], 0), (EQ2, 0))
            dvout(([NVARS + MRELAS], 0), _BU, (["(' UPPER BOUNDS FOR VARIABLES  (IGNORE UNUSED ENTRIES.)')"], 0), (EQ2, 0))
            if EQ2[4] >= 2:
                ivout(([0], 0), (IDUM, 0), (["('0NON-BASIC INDICES THAT ARE NEGATIVE SHOW VARIABLES'         ' EXCHANGED AT A ZERO'/' STEP LENGTH')"], 0), (EQ2, 0))
                ivout(([0], 0), (IDUM, 0), (["(' WHEN COL. NO. LEAVING=COL. NO. ENTERING, THE ENTERING '     'VARIABLE MOVED'/' TO ITS BOUND.  IT REMAINS NON-BASIC.'/     ' WHEN COL. NO. OF BASIS EXCHANGED IS NEGATIVE, THE LEAVING'/   ' VARIABLE IS AT ITS UPPER BOUND.')"], 0), (EQ2, 0))
            _p1 = 20011
            continue
        if _p1 == 30012:
            IDUM[0] = INFO_[oINFO]
            ivout(([1], 0), (IDUM, 0), (["(' THE OUTPUT VALUE OF INFO IS')"], 0), (EQ2, 0))
            if EQ1[6]:
                ivout(([0], 0), (IDUM, 0), (["(' THIS IS A MINIMIZATION PROBLEM.')"], 0), (EQ2, 0))
            else:
                ivout(([0], 0), (IDUM, 0), (["(' THIS IS A MAXIMIZATION PROBLEM.')"], 0), (EQ2, 0))
            if EQ1[7]:
                ivout(([0], 0), (IDUM, 0), (["(' STEEPEST EDGE PRICING WAS USED.')"], 0), (EQ2, 0))
            else:
                ivout(([0], 0), (IDUM, 0), (["(' MINIMUM REDUCED COST PRICING WAS USED.')"], 0), (EQ2, 0))
            RDUM[0] = ddot(_NVARS, _COSTS, ([1], 0), _PRIMAL, ([1], 0))
            dvout(([1], 0), (RDUM, 0), (["(' OUTPUT VALUE OF THE OBJECTIVE FUNCTION')"], 0), (EQ2, 0))
            dvout(([NVARS + MRELAS], 0), _PRIMAL, (["(' THE OUTPUT INDEPENDENT AND DEPENDENT VARIABLES')"], 0), (EQ2, 0))
            dvout(([MRELAS + NVARS], 0), _DUALS, (["(' THE OUTPUT DUAL VARIABLES')"], 0), (EQ2, 0))
            ivout(([NVARS + MRELAS], 0), _IBASIS, (["(' VARIABLE INDICES IN POSITIONS 1-MRELAS ARE BASIC.')"], 0), (EQ2, 0))
            IDUM[0] = ITLP
            ivout(([1], 0), (IDUM, 0), (["(' NO. OF ITERATIONS')"], 0), (EQ2, 0))
            IDUM[0] = NREDC_[0]
            ivout(([1], 0), (IDUM, 0), (["(' NO. OF FULL REDECOMPS')"], 0), (EQ2, 0))
            _p1 = NPR012
            continue
            _p1 = 30021
        if _p1 == 30021:
            IDUM[0] = ITLP + 1
            ivout(([1], 0), (IDUM, 0), (["('0ITERATION NUMBER')"], 0), (EQ2, 0))
            IDUM[0] = IBASIS_[oIBASIS+abs(ILEAVE_[0])]
            ivout(([1], 0), (IDUM, 0), (["(' INDEX OF VARIABLE ENTERING THE BASIS')"], 0), (EQ2, 0))
            IDUM[0] = ILEAVE_[0]
            ivout(([1], 0), (IDUM, 0), (["(' COLUMN OF THE BASIS EXCHANGED')"], 0), (EQ2, 0))
            IDUM[0] = IBASIS_[oIBASIS+IENTER_[0]]
            ivout(([1], 0), (IDUM, 0), (["(' INDEX OF VARIABLE LEAVING THE BASIS')"], 0), (EQ2, 0))
            RDUM[0] = THETA_[0]
            dvout(([1], 0), (RDUM, 0), (["(' LENGTH OF THE EXCHANGE STEP')"], 0), (EQ2, 0))
            if EQ2[4] >= 3:
                dvout(_MRELAS, _RPRIM, (["(' BASIC (INTERNAL) PRIMAL SOLN.')"], 0), (EQ2, 0))
                ivout(([NVARS + MRELAS], 0), _IBASIS, (["(' VARIABLE INDICES IN POSITIONS 1-MRELAS ARE BASIC.')"], 0), (EQ2, 0))
                ivout(([NVARS + MRELAS], 0), _IBB, (["(' IBB ARRAY')"], 0), (EQ2, 0))
                dvout(_MRELAS, _RHS, (["(' TRANSLATED RHS')"], 0), (EQ2, 0))
                dvout(_MRELAS, _DUALS, (["(' BASIC (INTERNAL) DUAL SOLN.')"], 0), (EQ2, 0))
            _p1 = 20266
            continue
        if _p1 == 30001:
            if not EQ1[3]:
                _p1 = 20314
                continue
            _p1 = 30020
            continue
        if _p1 == 20317:
            _p1 = 20314
        if _p1 == 20314:
            if IMAT_[oIMAT+LMX-1] != -1:
                sclosm((EQ2, 1))
            return
        break
