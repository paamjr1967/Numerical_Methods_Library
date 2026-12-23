from .._rt import _io, _pad
from .dbndac import dbndac
from .dbndsl import dbndsl
from .dcopy import dcopy
from .dfspvn import dfspvn
from .dscal import dscal
from .dsort import dsort
from .xermsg import xermsg

def defcmn(_NDATA, _XDATA, _YDATA, _SDDATA, _NORD, _NBKPT, _BKPTIN, _MDEIN, _MDEOUT, _COEFF, _BF, _XTEMP, _PTEMP, _BKPT, _G, _MDG, _W, _MDW, _LW):
    """Subsidiary to DEFC"""
    NDATA = _NDATA[0][_NDATA[1]]
    NORD = _NORD[0][_NORD[1]]
    NBKPT = _NBKPT[0][_NBKPT[1]]
    MDEIN = _MDEIN[0][_MDEIN[1]]
    MDEOUT_, oMDEOUT = _MDEOUT
    MDG = _MDG[0][_MDG[1]]
    MDW = _MDW[0][_MDW[1]]
    LW = _LW[0][_LW[1]]
    DUMMY_ = [0.0]
    RNORM_ = [0.0]
    IP_ = [0]
    IR_ = [0]
    XMAX = XMIN = XVAL = 0.0
    I = IDATA = ILEFT = INTSEQ = IROW = L = MT = N = NB = NORDM1 = NORDP1 = NP1 = 0
    XERN1 = XERN2 = '        '
    XDATA_, oXDATA_ = _XDATA
    oXDATA = oXDATA_ - 1
    YDATA_, oYDATA_ = _YDATA
    oYDATA = oYDATA_ - 1
    SDDATA_, oSDDATA_ = _SDDATA
    oSDDATA = oSDDATA_ - 1
    BKPTIN_, oBKPTIN_ = _BKPTIN
    oBKPTIN = oBKPTIN_ - 1
    COEFF_, oCOEFF_ = _COEFF
    oCOEFF = oCOEFF_ - 1
    BF_, oBF_ = _BF
    s1BF = NORD
    oBF = oBF_ - s1BF - 1
    XTEMP_, oXTEMP_ = _XTEMP
    oXTEMP = oXTEMP_ - 1
    PTEMP_, oPTEMP_ = _PTEMP
    oPTEMP = oPTEMP_ - 1
    BKPT_, oBKPT_ = _BKPT
    oBKPT = oBKPT_ - 1
    G_, oG_ = _G
    s1G = MDG
    oG = oG_ - s1G - 1
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    _j = 0
    N = NBKPT - NORD
    NP1 = N + 1
    dcopy(([N], 0), ([0.0], 0), ([0], 0), _COEFF, ([1], 0))
    MDEOUT_[oMDEOUT] = -1
    if NORD < 1 or NORD > 20:
        xermsg((['SLATEC'], 0), (['DEFCMN'], 0), (['IN DEFC, THE ORDER OF THE B-SPLINE MUST BE 1 THRU 20.'], 0), ([3], 0), ([1], 0))
        return
    if NBKPT < 2*NORD:
        xermsg((['SLATEC'], 0), (['DEFCMN'], 0), (['IN DEFC, THE NUMBER OF KNOTS MUST BE AT LEAST TWICE ' + 'THE B-SPLINE ORDER.'], 0), ([4], 0), ([1], 0))
        return
    if NDATA < 0:
        xermsg((['SLATEC'], 0), (['DEFCMN'], 0), (['IN DEFC, THE NUMBER OF DATA POINTS MUST BE NONNEGATIVE.'], 0), ([5], 0), ([1], 0))
        return
    NB = (NBKPT - NORD + 3)*(NORD + 1) + (NBKPT + 1)*(NORD + 1) + 2*max(NBKPT, NDATA) + NBKPT + NORD*NORD
    if LW < NB:
        XERN1 = _pad(_io.sformat('(I8)', [NB]), 8)
        XERN2 = _pad(_io.sformat('(I8)', [LW]), 8)
        xermsg((['SLATEC'], 0), (['DEFCMN'], 0), (['IN DEFC, INSUFFICIENT STORAGE FOR W(*).  CHECK FORMULA ' + 'THAT READS LW.GE. ... .  NEED = ' + XERN1 + ' GIVEN = ' + XERN2], 0), ([6], 0), ([1], 0))
        MDEOUT_[oMDEOUT] = -1
        return
    if MDEIN != 1 and MDEIN != 2:
        xermsg((['SLATEC'], 0), (['DEFCMN'], 0), (['IN DEFC, INPUT VALUE OF MDEIN MUST BE 1-2.'], 0), ([7], 0), ([1], 0))
        return
    dcopy(_NBKPT, _BKPTIN, ([1], 0), _BKPT, ([1], 0))
    dsort(_BKPT, (DUMMY_, 0), _NBKPT, ([1], 0))
    XMIN = BKPT_[oBKPT+NORD]
    XMAX = BKPT_[oBKPT+NP1]
    NORDM1 = NORD - 1
    NORDP1 = NORD + 1
    dcopy(_NDATA, _XDATA, ([1], 0), _XTEMP, ([1], 0))
    for I in range(1, NDATA + 1):
        PTEMP_[oPTEMP+I] = float(I)
    if NDATA > 0:
        dsort(_XTEMP, _PTEMP, _NDATA, ([2], 0))
        XMIN = min(XMIN, XTEMP_[oXTEMP+1])
        XMAX = max(XMAX, XTEMP_[oXTEMP+NDATA])
    for I in range(1, NORD + 1):
        BKPT_[oBKPT+I] = min(BKPT_[oBKPT+I], XMIN)
    for I in range(NP1, NBKPT + 1):
        BKPT_[oBKPT+I] = max(BKPT_[oBKPT+I], XMAX)
    MT = 0
    IP_[0] = 1
    IR_[0] = 1
    ILEFT = NORD
    INTSEQ = 1
    for IDATA in range(1, NDATA + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                L = int(PTEMP_[oPTEMP+IDATA])
                XVAL = XDATA_[oXDATA+L]
                if XVAL >= BKPT_[oBKPT+ILEFT+1]:
                    dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([MT], 0), ([ILEFT - NORDM1], 0))
                    MT = 0
                    _r2 = range(ILEFT, N + 1)
                    for ILEFT in _r2:
                        if XVAL < BKPT_[oBKPT+ILEFT+1]:
                            _p1 = 140
                            _j = 140
                            break
                        if MDEIN == 2:
                            dcopy(([NORDP1], 0), (W_, oW+INTSEQ+s1W), _MDW, (G_, oG+IR_[0]+s1G), _MDG)
                            dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([1], 0), ([INTSEQ], 0))
                            INTSEQ = INTSEQ + 1
                    else: ILEFT = _r2.start + len(_r2)*_r2.step
                    if _j:
                        _j = 0; continue
                _p1 = 140
            if _p1 == 140:
                dfspvn(_BKPT, _NORD, ([1], 0), ([XVAL], 0), ([ILEFT], 0), _BF)
                IROW = IR_[0] + MT
                MT = MT + 1
                dcopy(_NORD, _BF, ([1], 0), (G_, oG+IROW+s1G), _MDG)
                G_[oG+IROW+NORDP1*s1G] = YDATA_[oYDATA+L]
                if SDDATA_[oSDDATA+L] != 0.0:
                    dscal(([NORDP1], 0), ([1.0/SDDATA_[oSDDATA+L]], 0), (G_, oG+IROW+s1G), _MDG)
                if IROW == MDG - 1:
                    dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([MT], 0), ([ILEFT - NORDM1], 0))
                    MT = 0
            break
    dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([MT], 0), ([ILEFT - NORDM1], 0))
    if MDEIN == 2:
        for I in range(INTSEQ, NP1 + 1):
            dcopy(([NORDP1], 0), (W_, oW+I+s1W), _MDW, (G_, oG+IR_[0]+s1G), _MDG)
            dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([1], 0), ([min(N, I)], 0))
    dcopy(([NORDP1], 0), ([0.0], 0), ([0], 0), (G_, oG+IR_[0]+s1G), _MDG)
    dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([1], 0), ([NP1], 0))
    for I in range(1, NP1 + 1):
        dcopy(([NORDP1], 0), (G_, oG+I+s1G), _MDG, (W_, oW+I+s1W), _MDW)
    for I in range(1, N + 1):
        if G_[oG+I+s1G] == 0.0:
            MDEOUT_[oMDEOUT] = 2
            return
    dbndsl(([1], 0), _G, _MDG, _NORD, (IP_, 0), (IR_, 0), _COEFF, ([N], 0), (RNORM_, 0))
    MDEOUT_[oMDEOUT] = 1
    return
