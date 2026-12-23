from .._rt import _idiv, _imod, _io, _pad
from .daxpy import daxpy
from .dbndac import dbndac
from .dbndsl import dbndsl
from .dcopy import dcopy
from .dfspvd import dfspvd
from .dfspvn import dfspvn
from .dlsei import dlsei
from .dscal import dscal
from .dsort import dsort
from .xermsg import xermsg

def dfcmn(_NDATA, _XDATA, _YDATA, _SDDATA, _NORD, _NBKPT, _BKPTIN, _NCONST, _XCONST, _YCONST, _NDERIV, _MODE, _COEFF, _BF, _XTEMP, _PTEMP, _BKPT, _G, _MDG, _W, _MDW, _WORK, _IWORK):
    """Subsidiary to FC"""
    NDATA = _NDATA[0][_NDATA[1]]
    NORD = _NORD[0][_NORD[1]]
    NBKPT = _NBKPT[0][_NBKPT[1]]
    NCONST = _NCONST[0][_NCONST[1]]
    MODE_, oMODE = _MODE
    MDG = _MDG[0][_MDG[1]]
    MDW = _MDW[0][_MDW[1]]
    DUMMY_ = [0.0]
    RNORM_ = [0.0]
    RNORME_ = [0.0]
    RNORML_ = [0.0]
    IP_ = [0]
    IR_ = [0]
    XMAX = XMIN = XVAL = YVAL = 0.0
    I = IDATA = IDERIV = ILEFT = INTRVL = INTW1 = IROW = ITYPE = IW1 = IW2 = L = LW = 0
    MT = N = NB = NEQCON = NINCON = NORDM1 = NORDP1 = NP1 = 0
    BAND = NEW = VAR = False
    XERN1 = '        '
    XDATA_, oXDATA_ = _XDATA
    oXDATA = oXDATA_ - 1
    YDATA_, oYDATA_ = _YDATA
    oYDATA = oYDATA_ - 1
    SDDATA_, oSDDATA_ = _SDDATA
    oSDDATA = oSDDATA_ - 1
    BKPTIN_, oBKPTIN_ = _BKPTIN
    oBKPTIN = oBKPTIN_ - 1
    XCONST_, oXCONST_ = _XCONST
    oXCONST = oXCONST_ - 1
    YCONST_, oYCONST_ = _YCONST
    oYCONST = oYCONST_ - 1
    NDERIV_, oNDERIV_ = _NDERIV
    oNDERIV = oNDERIV_ - 1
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
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    PRGOPT = [0.0]*10
    if NORD < 1 or NORD > 20:
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, THE ORDER OF THE B-SPLINE MUST BE 1 THRU 20.'], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    elif NBKPT < 2*NORD:
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, THE NUMBER OF KNOTS MUST BE AT LEAST TWICE ' + 'THE B-SPLINE ORDER.'], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    if NDATA < 0:
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, THE NUMBER OF DATA POINTS MUST BE NONNEGATIVE.'], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    IW1 = IWORK_[oIWORK+1]
    IW2 = IWORK_[oIWORK+2]
    NB = (NBKPT - NORD + 3)*(NORD + 1) + 2*max(NDATA, NBKPT) + NBKPT + NORD*NORD
    if IW1 < NB:
        XERN1 = _pad(_io.sformat('(I8)', [NB]), 8)
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, INSUFFICIENT STORAGE FOR W(*).  CHECK NB = ' + XERN1], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    if MODE_[oMODE] == 1:
        BAND = True
        VAR = False
        NEW = True
    elif MODE_[oMODE] == 2:
        BAND = False
        VAR = True
        NEW = True
    elif MODE_[oMODE] == 3:
        BAND = True
        VAR = False
        NEW = False
    elif MODE_[oMODE] == 4:
        BAND = False
        VAR = True
        NEW = False
    else:
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, INPUT VALUE OF MODE MUST BE 1-4.'], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    MODE_[oMODE] = 0
    dcopy(_NBKPT, _BKPTIN, ([1], 0), _BKPT, ([1], 0))
    dsort(_BKPT, (DUMMY_, 0), _NBKPT, ([1], 0))
    NEQCON = 0
    NINCON = 0
    for I in range(1, NCONST + 1):
        L = NDERIV_[oNDERIV+I]
        ITYPE = _imod(L, 4)
        if ITYPE < 2:
            NINCON = NINCON + 1
        else:
            NEQCON = NEQCON + 1
    N = NBKPT - NORD
    NP1 = N + 1
    LW = NB + (NP1 + NCONST)*NP1 + 2*(NEQCON + NP1) + (NINCON + NP1) + (NINCON + 2)*(NP1 + 6)
    INTW1 = NINCON + 2*NP1
    XMIN = BKPT_[oBKPT+NORD]
    XMAX = BKPT_[oBKPT+NP1]
    for I in range(1, NCONST + 1):
        XMIN = min(XMIN, XCONST_[oXCONST+I])
        XMAX = max(XMAX, XCONST_[oXCONST+I])
    NORDM1 = NORD - 1
    NORDP1 = NORD + 1
    PRGOPT[0] = 4.0
    PRGOPT[1] = 1.0
    if VAR:
        PRGOPT[2] = 1.0
    else:
        PRGOPT[2] = 0.0
    PRGOPT[3] = 7.0
    PRGOPT[4] = 4.0
    PRGOPT[5] = 0.0001
    PRGOPT[6] = 10.0
    PRGOPT[7] = 5.0
    PRGOPT[8] = 0.0001
    PRGOPT[9] = 1.0
    IWORK_[oIWORK+1] = 0
    IWORK_[oIWORK+2] = 0
    if NEW:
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
        for IDATA in range(1, NDATA + 1):
            L = int(PTEMP_[oPTEMP+IDATA])
            XVAL = XDATA_[oXDATA+L]
            if XVAL >= BKPT_[oBKPT+ILEFT+1]:
                dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([MT], 0), ([ILEFT - NORDM1], 0))
                MT = 0
                while True:
                    if XVAL >= BKPT_[oBKPT+ILEFT+1] and ILEFT < N:
                        ILEFT = ILEFT + 1
                        continue
                    break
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
        dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([MT], 0), ([ILEFT - NORDM1], 0))
        dcopy(([NORDP1], 0), ([0.0], 0), ([0], 0), (G_, oG+IR_[0]+s1G), _MDG)
        dbndac(_G, _MDG, _NORD, (IP_, 0), (IR_, 0), ([1], 0), ([NP1], 0))
    BAND = BAND and NCONST == 0
    for I in range(1, N + 1):
        BAND = BAND and G_[oG+I+s1G] != 0.0
    if BAND:
        dbndsl(([1], 0), _G, _MDG, _NORD, (IP_, 0), (IR_, 0), _COEFF, ([N], 0), (RNORM_, 0))
        return
    if IW1 < LW:
        XERN1 = _pad(_io.sformat('(I8)', [LW]), 8)
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, INSUFFICIENT STORAGE FOR W(*).  CHECK LW = ' + XERN1], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    if IW2 < INTW1:
        XERN1 = _pad(_io.sformat('(I8)', [INTW1]), 8)
        xermsg((['SLATEC'], 0), (['DFCMN'], 0), (['IN DFC, INSUFFICIENT STORAGE FOR IW(*).  CHECK IW1 = ' + XERN1], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = -1
        return
    NEQCON = 0
    for IDATA in range(1, NCONST + 1):
        L = NDERIV_[oNDERIV+IDATA]
        ITYPE = _imod(L, 4)
        if ITYPE > 1:
            IDERIV = _idiv(L, 4)
            NEQCON = NEQCON + 1
            ILEFT = NORD
            XVAL = XCONST_[oXCONST+IDATA]
            while True:
                if not (XVAL < BKPT_[oBKPT+ILEFT+1] or ILEFT >= N):
                    ILEFT = ILEFT + 1
                    continue
                break
            dfspvd(_BKPT, _NORD, ([XVAL], 0), ([ILEFT], 0), _BF, ([IDERIV + 1], 0))
            dcopy(([NP1], 0), ([0.0], 0), ([0], 0), (W_, oW+NEQCON+s1W), _MDW)
            dcopy(_NORD, (BF_, oBF+(IDERIV + 1)*s1BF+1), ([1], 0), (W_, oW+NEQCON+(ILEFT - NORDM1)*s1W), _MDW)
            if ITYPE == 2:
                W_[oW+NEQCON+NP1*s1W] = YCONST_[oYCONST+IDATA]
            else:
                ILEFT = NORD
                YVAL = YCONST_[oYCONST+IDATA]
                while True:
                    if not (YVAL < BKPT_[oBKPT+ILEFT+1] or ILEFT >= N):
                        ILEFT = ILEFT + 1
                        continue
                    break
                dfspvd(_BKPT, _NORD, ([YVAL], 0), ([ILEFT], 0), _BF, ([IDERIV + 1], 0))
                daxpy(_NORD, ([-1.0], 0), (BF_, oBF+(IDERIV + 1)*s1BF+1), ([1], 0), (W_, oW+NEQCON+(ILEFT - NORDM1)*s1W), _MDW)
    for I in range(1, NP1 + 1):
        IROW = I + NEQCON
        dcopy(([N], 0), ([0.0], 0), ([0], 0), (W_, oW+IROW+s1W), _MDW)
        dcopy(([min(NP1 - I, NORD)], 0), (G_, oG+I+s1G), _MDG, (W_, oW+IROW+I*s1W), _MDW)
        W_[oW+IROW+NP1*s1W] = G_[oG+I+NORDP1*s1G]
    NINCON = 0
    for IDATA in range(1, NCONST + 1):
        L = NDERIV_[oNDERIV+IDATA]
        ITYPE = _imod(L, 4)
        if ITYPE < 2:
            IDERIV = _idiv(L, 4)
            NINCON = NINCON + 1
            ILEFT = NORD
            XVAL = XCONST_[oXCONST+IDATA]
            while True:
                if not (XVAL < BKPT_[oBKPT+ILEFT+1] or ILEFT >= N):
                    ILEFT = ILEFT + 1
                    continue
                break
            dfspvd(_BKPT, _NORD, ([XVAL], 0), ([ILEFT], 0), _BF, ([IDERIV + 1], 0))
            IROW = NEQCON + NP1 + NINCON
            dcopy(([N], 0), ([0.0], 0), ([0], 0), (W_, oW+IROW+s1W), _MDW)
            INTRVL = ILEFT - NORDM1
            dcopy(_NORD, (BF_, oBF+(IDERIV + 1)*s1BF+1), ([1], 0), (W_, oW+IROW+INTRVL*s1W), _MDW)
            if ITYPE == 1:
                W_[oW+IROW+NP1*s1W] = YCONST_[oYCONST+IDATA]
            else:
                W_[oW+IROW+NP1*s1W] = -YCONST_[oYCONST+IDATA]
                dscal(_NORD, ([-1.0], 0), (W_, oW+IROW+INTRVL*s1W), _MDW)
    dlsei(_W, _MDW, ([NEQCON], 0), ([NP1], 0), ([NINCON], 0), ([N], 0), (PRGOPT, 0), _COEFF, (RNORME_, 0), (RNORML_, 0), _MODE, _WORK, _IWORK)
    return
