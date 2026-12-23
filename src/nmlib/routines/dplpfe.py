from .._rt import _imod
from .dasum import dasum
from .dcopy import dcopy
from .dprwpg import dprwpg
from .idloc import idloc
from .la05bd import la05bd

def dplpfe(_MRELAS, _NVARS, _LMX, _LBM, _IENTER, _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, _ERDNRM, _EPS, _GG, _DULNRM, _DIRNRM, _AMAT, _BASMAT, _CSC, _WR, _WW, _BL, _BU, _RZ, _RG, _COLNRM, _DUALS, _FOUND):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    LMX = _LMX[0][_LMX[1]]
    LBM = _LBM[0][_LBM[1]]
    IENTER_, oIENTER = _IENTER
    ERDNRM = _ERDNRM[0][_ERDNRM[1]]
    EPS = _EPS[0][_EPS[1]]
    GG = _GG[0][_GG[1]]
    DULNRM = _DULNRM[0][_DULNRM[1]]
    DIRNRM_, oDIRNRM = _DIRNRM
    FOUND_, oFOUND = _FOUND
    CNORM = ONE = RATIO = RCOST = RMAX = ZERO = 0.0
    TRANS = False
    LPG = I = N20002 = J = ILOW = IL1 = IPAGE = IHI = IU1 = KEY = N20050 = 0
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
    BL_, oBL_ = _BL
    oBL = oBL_ - 1
    BU_, oBU_ = _BU
    oBU = oBU_ - 1
    RZ_, oRZ_ = _RZ
    oRZ = oRZ_ - 1
    RG_, oRG_ = _RG
    oRG = oRG_ - 1
    COLNRM_, oCOLNRM_ = _COLNRM
    oCOLNRM = oCOLNRM_ - 1
    DUALS_, oDUALS_ = _DUALS
    oDUALS = oDUALS_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            LPG = LMX - (NVARS + 4)
            ZERO = 0.0
            ONE = 1.0
            RMAX = ZERO
            FOUND_[oFOUND] = False
            I = MRELAS + 1
            N20002 = MRELAS + NVARS
            _p1 = 20003
            continue
        if _p1 == 20002:
            I = I + 1
            _p1 = 20003
        if _p1 == 20003:
            if not N20002 - I < 0:
                J = IBASIS_[oIBASIS+I]
                if J > 0:
                    if IBB_[oIBB+J] == 0:
                        _p1 = 20002
                        continue
                    if IND_[oIND+J] == 3:
                        if BU_[oBU+J] - BL_[oBL+J] <= EPS*(abs(BL_[oBL+J]) + abs(BU_[oBU+J])):
                            _p1 = 20002
                            continue
                    RCOST = RZ_[oRZ+J]
                    if _imod(IBB_[oIBB+J], 2) == 0:
                        RCOST = -RCOST
                    if IND_[oIND+J] == 4:
                        RCOST = -abs(RCOST)
                    CNORM = ONE
                    if J <= NVARS:
                        CNORM = COLNRM_[oCOLNRM+J]
                    if RCOST + ERDNRM*DULNRM*CNORM < ZERO:
                        FOUND_[oFOUND] = True
                        RATIO = RCOST*RCOST/RG_[oRG+J]
                        if RATIO > RMAX:
                            RMAX = RATIO
                            IENTER_[oIENTER] = I
                _p1 = 20002
                continue
            if not FOUND_[oFOUND]:
                return
            J = IBASIS_[oIBASIS+IENTER_[oIENTER]]
            WW_[oWW+1] = ZERO
            dcopy(_MRELAS, _WW, ([0], 0), _WW, ([1], 0))
            if J <= NVARS:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if J == 1:
                            ILOW = NVARS + 5
                        else:
                            ILOW = IMAT_[oIMAT+J+3] + 1
                        IL1 = idloc(([ILOW], 0), _AMAT, _IMAT)
                        if IL1 >= LMX - 1:
                            ILOW = ILOW + 2
                            IL1 = idloc(([ILOW], 0), _AMAT, _IMAT)
                        IPAGE = abs(IMAT_[oIMAT+LMX-1])
                        IHI = IMAT_[oIMAT+J+4] - (ILOW - IL1)
                        while True:
                            IU1 = min(LMX - 2, IHI)
                            if not IL1 > IU1:
                                _r3 = range(IL1, IU1 + 1)
                                for I in _r3:
                                    WW_[oWW+IMAT_[oIMAT+I]] = AMAT_[oAMAT+I]*CSC_[oCSC+J]
                                else: I = _r3.start + len(_r3)*_r3.step
                                if IHI <= LMX - 2:
                                    _p2 = 20037
                                    _j = 20037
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
                        _p2 = 20037
                    if _p2 == 20037:
                        pass
                    break
            else:
                if IND_[oIND+J] == 2:
                    WW_[oWW+J - NVARS] = ONE
                else:
                    WW_[oWW+J - NVARS] = -ONE
            TRANS = False
            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
            if not (_imod(IBB_[oIBB+J], 2) == 0 or IND_[oIND+J] == 4 and RZ_[oRZ+J] > ZERO):
                DIRNRM_[oDIRNRM] = dasum(_MRELAS, _WW, ([1], 0))
                dcopy(_MRELAS, _WR, ([1], 0), _DUALS, ([1], 0))
                return
            I = 1
            N20050 = MRELAS
            _p1 = 20051
            continue
        if _p1 == 20050:
            I = I + 1
            _p1 = 20051
        if _p1 == 20051:
            if N20050 - I < 0:
                DIRNRM_[oDIRNRM] = dasum(_MRELAS, _WW, ([1], 0))
                dcopy(_MRELAS, _WR, ([1], 0), _DUALS, ([1], 0))
                return
            WW_[oWW+I] = -WW_[oWW+I]
            _p1 = 20050
            continue
        break
