from .._rt import _imod
from .dasum import dasum
from .dcopy import dcopy
from .dprwpg import dprwpg
from .idloc import idloc
from .la05bd import la05bd

def dplpce(_MRELAS, _NVARS, _LMX, _LBM, _ITLP, _ITBRC, _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, _ERDNRM, _EPS, _TUNE, _GG, _AMAT, _BASMAT, _CSC, _WR, _WW, _PRIMAL, _ERD, _ERP, _SINGLR, _REDBAS):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    LMX = _LMX[0][_LMX[1]]
    LBM = _LBM[0][_LBM[1]]
    ITLP = _ITLP[0][_ITLP[1]]
    ITBRC = _ITBRC[0][_ITBRC[1]]
    ERDNRM_, oERDNRM = _ERDNRM
    EPS = _EPS[0][_EPS[1]]
    TUNE = _TUNE[0][_TUNE[1]]
    GG = _GG[0][_GG[1]]
    SINGLR_, oSINGLR = _SINGLR
    REDBAS = _REDBAS[0][_REDBAS[1]]
    FACTOR = ONE = ZERO = TEN = 0.0
    TRANS = PAGEPL = False
    LPG = I = N20002 = J = N20012 = N20016 = N20023 = ILOW = IL1 = IPAGE = IHI = IU1 = 0
    KEY = L = N20047 = N20057 = N20061 = 0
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
    WW_, oWW_ = _WW
    oWW = oWW_ - 1
    PRIMAL_, oPRIMAL_ = _PRIMAL
    oPRIMAL = oPRIMAL_ - 1
    ERD_, oERD_ = _ERD
    oERD = oERD_ - 1
    ERP_, oERP_ = _ERP
    oERP = oERP_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ZERO = 0.0
            ONE = 1.0
            TEN = 10.0
            LPG = LMX - (NVARS + 4)
            SINGLR_[oSINGLR] = False
            FACTOR = 0.01
            I = 1
            N20002 = MRELAS
            _p1 = 20003
            continue
        if _p1 == 20002:
            I = I + 1
            _p1 = 20003
        if _p1 == 20003:
            if not N20002 - I < 0:
                J = IBASIS_[oIBASIS+I]
                if J <= NVARS:
                    WW_[oWW+I] = PRIMAL_[oPRIMAL+J]
                else:
                    if IND_[oIND+J] == 2:
                        WW_[oWW+I] = ONE
                    else:
                        WW_[oWW+I] = -ONE
                _p1 = 20002
                continue
            I = 1
            N20012 = MRELAS
            _p1 = 20013
            continue
        if _p1 == 20012:
            I = I + 1
            _p1 = 20013
        if _p1 == 20013:
            if not N20012 - I < 0:
                WW_[oWW+I] = WW_[oWW+I] + TEN*EPS*WW_[oWW+I]
                _p1 = 20012
                continue
            TRANS = True
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
            I = 1
            N20016 = MRELAS
            _p1 = 20017
            continue
        if _p1 == 20016:
            I = I + 1
            _p1 = 20017
        if _p1 == 20017:
            if not N20016 - I < 0:
                ERD_[oERD+I] = max(abs(WW_[oWW+I] - ONE), EPS)*TUNE
                SINGLR_[oSINGLR] = SINGLR_[oSINGLR] or ERD_[oERD+I] >= FACTOR
                _p1 = 20016
                continue
            ERDNRM_[oERDNRM] = dasum(_MRELAS, _ERD, ([1], 0))
            if not (_imod(ITLP, ITBRC) == 0 or REDBAS):
                return
            WW_[oWW+1] = ZERO
            dcopy(_MRELAS, _WW, ([0], 0), _WW, ([1], 0))
            PAGEPL = True
            J = 1
            N20023 = NVARS
            _p1 = 20024
            continue
        if _p1 == 20023:
            J = J + 1
            _p1 = 20024
        if _p1 == 20024:
            if not N20023 - J < 0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if IBB_[oIBB+J] >= ZERO:
                            PAGEPL = True
                            _p1 = 20023
                            _j = 20023
                            break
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
                                for I in _r3:
                                    WW_[oWW+IMAT_[oIMAT+I]] = WW_[oWW+IMAT_[oIMAT+I]] + AMAT_[oAMAT+I]*CSC_[oCSC+J]
                                else: I = _r3.start + len(_r3)*_r3.step
                                if IHI <= LMX - 2:
                                    _p2 = 20040
                                    _j = 20040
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
                        _p2 = 20040
                    if _p2 == 20040:
                        PAGEPL = IHI == LMX - 2
                        _p1 = 20023
                        _j = 20023
                        break
                    break
                if _j:
                    _j = 0; continue
            L = 1
            N20047 = MRELAS
            _p1 = 20048
            continue
        if _p1 == 20047:
            L = L + 1
            _p1 = 20048
        if _p1 == 20048:
            if not N20047 - L < 0:
                J = IBASIS_[oIBASIS+L]
                if J > NVARS:
                    I = J - NVARS
                    if IND_[oIND+J] == 2:
                        WW_[oWW+I] = WW_[oWW+I] + ONE
                    else:
                        WW_[oWW+I] = WW_[oWW+I] - ONE
                _p1 = 20047
                continue
            I = 1
            N20057 = MRELAS
            _p1 = 20058
            continue
        if _p1 == 20057:
            I = I + 1
            _p1 = 20058
        if _p1 == 20058:
            if not N20057 - I < 0:
                WW_[oWW+I] = WW_[oWW+I] + TEN*EPS*WW_[oWW+I]
                _p1 = 20057
                continue
            TRANS = False
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
            I = 1
            N20061 = MRELAS
            _p1 = 20062
            continue
        if _p1 == 20061:
            I = I + 1
            _p1 = 20062
        if _p1 == 20062:
            if N20061 - I < 0:
                return
            ERP_[oERP+I] = max(abs(WW_[oWW+I] - ONE), EPS)*TUNE
            SINGLR_[oSINGLR] = SINGLR_[oSINGLR] or ERP_[oERP+I] >= FACTOR
            _p1 = 20061
            continue
        break
