from .._rt import _imod
from .dcopy import dcopy
from .ddot import ddot
from .dprwpg import dprwpg
from .idloc import idloc
from .la05bd import la05bd

def dpincw(_MRELAS, _NVARS, _LMX, _LBM, _NPP, _JSTRT, _IBASIS, _IMAT, _IBRC, _IPR, _IWR, _IND, _IBB, _COSTSC, _GG, _ERDNRM, _DULNRM, _AMAT, _BASMAT, _CSC, _WR, _WW, _RZ, _RG, _COSTS, _COLNRM, _DUALS, _STPEDG):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    LMX = _LMX[0][_LMX[1]]
    LBM = _LBM[0][_LBM[1]]
    NPP = _NPP[0][_NPP[1]]
    JSTRT_, oJSTRT = _JSTRT
    COSTSC = _COSTSC[0][_COSTSC[1]]
    GG = _GG[0][_GG[1]]
    ERDNRM = _ERDNRM[0][_ERDNRM[1]]
    DULNRM = _DULNRM[0][_DULNRM[1]]
    STPEDG = _STPEDG[0][_STPEDG[1]]
    ONE = RZJ = SCALR = ZERO = RCOST = CNORM = 0.0
    PAGEPL = TRANS = False
    LPG = NNEGRC = J = ILOW = IL1 = IPAGE = IHI = IU1 = I = KEY = 0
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
    RZ_, oRZ_ = _RZ
    oRZ = oRZ_ - 1
    RG_, oRG_ = _RG
    oRG = oRG_ - 1
    COSTS_, oCOSTS_ = _COSTS
    oCOSTS = oCOSTS_ - 1
    COLNRM_, oCOLNRM_ = _COLNRM
    oCOLNRM = oCOLNRM_ - 1
    DUALS_, oDUALS_ = _DUALS
    oDUALS = oDUALS_ - 1
    _j = 0
    LPG = LMX - (NVARS + 4)
    ZERO = 0.0
    ONE = 1.0
    PAGEPL = True
    RZ_[oRZ+1] = ZERO
    dcopy(([NVARS + MRELAS], 0), _RZ, ([0], 0), _RZ, ([1], 0))
    RG_[oRG+1] = ONE
    dcopy(([NVARS + MRELAS], 0), _RG, ([0], 0), _RG, ([1], 0))
    NNEGRC = 0
    J = JSTRT_[oJSTRT]
    while True:
        if IBB_[oIBB+J] <= 0:
            PAGEPL = True
        else:
            if J <= NVARS:
                _p1 = 0
                while True:
                    if _p1 == 0:
                        RZJ = COSTSC*COSTS_[oCOSTS+J]
                        WW_[oWW+1] = ZERO
                        dcopy(_MRELAS, _WW, ([0], 0), _WW, ([1], 0))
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
                                _r2 = range(IL1, IU1 + 1)
                                for I in _r2:
                                    RZJ = RZJ - AMAT_[oAMAT+I]*DUALS_[oDUALS+IMAT_[oIMAT+I]]
                                    WW_[oWW+IMAT_[oIMAT+I]] = AMAT_[oAMAT+I]*CSC_[oCSC+J]
                                else: I = _r2.start + len(_r2)*_r2.step
                                if IHI <= LMX - 2:
                                    _p1 = 20020
                                    _j = 20020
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
                        _p1 = 20020
                    if _p1 == 20020:
                        PAGEPL = IHI == LMX - 2
                        RZ_[oRZ+J] = RZJ*CSC_[oCSC+J]
                        if STPEDG:
                            TRANS = False
                            la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
                            RG_[oRG+J] = ddot(_MRELAS, _WW, ([1], 0), _WW, ([1], 0)) + ONE
                    break
            else:
                PAGEPL = True
                WW_[oWW+1] = ZERO
                dcopy(_MRELAS, _WW, ([0], 0), _WW, ([1], 0))
                SCALR = -ONE
                if IND_[oIND+J] == 2:
                    SCALR = ONE
                I = J - NVARS
                RZ_[oRZ+J] = -(SCALR*DUALS_[oDUALS+I])
                WW_[oWW+I] = SCALR
                if STPEDG:
                    TRANS = False
                    la05bd(_BASMAT, _IBRC, _LBM, _MRELAS, _IPR, _IWR, _WR, _GG, _WW, ([TRANS], 0))
                    RG_[oRG+J] = ddot(_MRELAS, _WW, ([1], 0), _WW, ([1], 0)) + ONE
        RCOST = RZ_[oRZ+J]
        if _imod(IBB_[oIBB+J], 2) == 0:
            RCOST = -RCOST
        if IND_[oIND+J] == 4:
            RCOST = -abs(RCOST)
        CNORM = ONE
        if J <= NVARS:
            CNORM = COLNRM_[oCOLNRM+J]
        if RCOST + ERDNRM*DULNRM*CNORM < ZERO:
            NNEGRC = NNEGRC + 1
        J = _imod(J, MRELAS + NVARS) + 1
        if NNEGRC >= NPP or J == JSTRT_[oJSTRT]:
            JSTRT_[oJSTRT] = J
            return
        continue
