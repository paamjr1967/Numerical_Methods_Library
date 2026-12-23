from .._rt import _io, _pad
from .dbolsm import dbolsm
from .dcopy import dcopy
from .dnrm2 import dnrm2
from .drot import drot
from .drotg import drotg
from .idamax import idamax
from .xermsg import xermsg

IGO_ = [0]
LOCACC_ = [0]
LOPT_ = [0]
ISCALE_ = [0]

def dbols(_W, _MDW, _MROWS, _NCOLS, _BL, _BU, _IND, _IOPT, _X, _RNORM, _MODE, _RW, _IW):
    """Solve the problem E*X = F (in the least  squares  sense) with bounds on selected X values."""
    MDW = _MDW[0][_MDW[1]]
    MROWS_, oMROWS = _MROWS
    NCOLS = _NCOLS[0][_NCOLS[1]]
    RNORM_, oRNORM = _RNORM
    MODE_, oMODE = _MODE
    SC_ = [0.0]
    SS_ = [0.0]
    ONE = ZERO = 0.0
    CHECKL = False
    XERN1 = XERN2 = '        '
    XERN3 = XERN4 = '                '
    NERR = J = LENX = LP = LDS = IP = JP = LOCDIM = LMDW = LNDW = LLB = LLX = 0
    LLRW = LLIW = LIOPT = INROWS = MNEW = I = IBIG = 0
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    BL_, oBL_ = _BL
    oBL = oBL_ - 1
    BU_, oBU_ = _BU
    oBU = oBU_ - 1
    IND_, oIND_ = _IND
    oIND = oIND_ - 1
    IOPT_, oIOPT_ = _IOPT
    oIOPT = oIOPT_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    RW_, oRW_ = _RW
    oRW = oRW_ - 1
    IW_, oIW_ = _IW
    oIW = oIW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NERR = 0
            MODE_[oMODE] = 0
            if IGO_[0] == 0:
                if MDW <= 0:
                    XERN1 = _pad(_io.sformat('(I8)', [MDW]), 8)
                    xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['MDW = ' + XERN1 + ' MUST BE POSITIVE.'], 0), ([2], 0), ([1], 0))
                    _p1 = 190
                    continue
                if NCOLS <= 0:
                    XERN1 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                    xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['NCOLS = ' + XERN1 + ' THE NO. OF VARIABLES MUST BE POSITIVE.'], 0), ([3], 0), ([1], 0))
                    _p1 = 190
                    continue
                for J in range(1, NCOLS + 1):
                    if IND_[oIND+J] < 1 or IND_[oIND+J] > 4:
                        XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [IND_[oIND+J]]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['IND(' + XERN1 + ') = ' + XERN2 + ' MUST BE 1-4.'], 0), ([4], 0), ([1], 0))
                        _p1 = 190
                        _j = 190
                        break
                if _j:
                    _j = 0; continue
                for J in range(1, NCOLS + 1):
                    if IND_[oIND+J] == 3:
                        if BL_[oBL+J] > BU_[oBU+J]:
                            XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                            XERN3 = _pad(_io.sformat('(1PE15.6)', [BL_[oBL+J]]), 16)
                            XERN4 = _pad(_io.sformat('(1PE15.6)', [BU_[oBU+J]]), 16)
                            xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['BOUND BL(' + XERN1 + ') = ' + XERN3 + ' IS .GT. BU(' + XERN1 + ') = ' + XERN4], 0), ([5], 0), ([1], 0))
                            _p1 = 190
                            _j = 190
                            break
                if _j:
                    _j = 0; continue
                ZERO = 0.0
                ONE = 1.0
                CHECKL = False
                LENX = NCOLS
                ISCALE_[0] = 1
                IGO_[0] = 2
                LOPT_[0] = 0
                LP = 0
                LDS = 0
                while True:
                    LP = LP + LDS
                    IP = IOPT_[oIOPT+LP+1]
                    JP = abs(IP)
                    if IP == 99:
                        if LOPT_[0] == 0:
                            LOPT_[0] = LP + 1
                    elif JP == 99:
                        LDS = 1
                        continue
                    elif JP == 1:
                        if IP > 0:
                            LOCACC_[0] = LP + 2
                            IOPT_[oIOPT+LOCACC_[0]+1] = 1
                            IGO_[0] = 1
                        LDS = 4
                        continue
                    elif JP == 2:
                        if IP > 0:
                            LOCDIM = LP + 2
                            LMDW = IOPT_[oIOPT+LOCDIM]
                            LNDW = IOPT_[oIOPT+LOCDIM+1]
                            LLB = IOPT_[oIOPT+LOCDIM+2]
                            LLX = IOPT_[oIOPT+LOCDIM+3]
                            LLRW = IOPT_[oIOPT+LOCDIM+4]
                            LLIW = IOPT_[oIOPT+LOCDIM+5]
                            LIOPT = IOPT_[oIOPT+LOCDIM+6]
                            CHECKL = True
                        LDS = 8
                        continue
                    elif JP == 3:
                        if IP > 0:
                            ISCALE_[0] = IOPT_[oIOPT+LP+2]
                            if ISCALE_[0] < 1 or ISCALE_[0] > 3:
                                XERN1 = _pad(_io.sformat('(I8)', [ISCALE_[0]]), 8)
                                xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['ISCALE OPTION = ' + XERN1 + ' MUST BE 1-3'], 0), ([7], 0), ([1], 0))
                                _p1 = 190
                                _j = 190
                                break
                        LDS = 2
                        continue
                    elif JP == 4:
                        if IP > 0:
                            ISCALE_[0] = 4
                            if IOPT_[oIOPT+LP+2] <= 0:
                                XERN1 = _pad(_io.sformat('(I8)', [IOPT_[oIOPT+LP+2]]), 8)
                                xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['OFFSET PAST X(NCOLS) (' + XERN1 + ') FOR USER-PROVIDED COLUMN SCALING MUST ' + 'BE POSITIVE.'], 0), ([8], 0), ([1], 0))
                                _p1 = 190
                                _j = 190
                                break
                            dcopy(_NCOLS, (X_, oX+NCOLS + IOPT_[oIOPT+LP+2]), ([1], 0), _RW, ([1], 0))
                            LENX = LENX + NCOLS
                            for J in range(1, NCOLS + 1):
                                if RW_[oRW+J] <= ZERO:
                                    XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                                    XERN3 = _pad(_io.sformat('(1PE15.6)', [RW_[oRW+J]]), 16)
                                    xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['EACH PROVIDED COLUMN SCALE FACTOR ' + 'MUST BE POSITIVE.$$COMPONENT ' + XERN1 + ' NOW = ' + XERN3], 0), ([9], 0), ([1], 0))
                                    _p1 = 190
                                    _j = 190
                                    break
                            if _j: break
                        LDS = 2
                        continue
                    elif JP == 5:
                        if IP > 0:
                            LOPT_[0] = IOPT_[oIOPT+LP+2]
                        LDS = 2
                        continue
                    elif JP == 6:
                        if IP > 0:
                            LP = IOPT_[oIOPT+LP+2] - 1
                            LDS = 0
                        else:
                            LDS = 2
                        continue
                    else:
                        XERN1 = _pad(_io.sformat('(I8)', [JP]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE OPTION NUMBER = ' + XERN1 + ' IS NOT DEFINED.'], 0), ([6], 0), ([1], 0))
                        _p1 = 190
                        _j = 190
                        break
                    break
                if _j:
                    _j = 0; continue
                if CHECKL:
                    if LMDW < MROWS_[oMROWS]:
                        XERN1 = _pad(_io.sformat('(I8)', [LMDW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [MROWS_[oMROWS]]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE ROW DIMENSION OF W(,) = ' + XERN1 + ' MUST BE .GE. THE NUMBER OF ROWS = ' + XERN2], 0), ([11], 0), ([1], 0))
                        _p1 = 190
                        continue
                    if LNDW < NCOLS + 1:
                        XERN1 = _pad(_io.sformat('(I8)', [LNDW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [NCOLS + 1]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE COLUMN DIMENSION OF W(,) = ' + XERN1 + ' MUST BE .GE. NCOLS+1 = ' + XERN2], 0), ([12], 0), ([1], 0))
                        _p1 = 190
                        continue
                    if LLB < NCOLS:
                        XERN1 = _pad(_io.sformat('(I8)', [LLB]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE DIMENSIONS OF THE ARRAYS BL(), BU(), AND IND() = ' + XERN1 + ' MUST BE .GE. NCOLS = ' + XERN2], 0), ([13], 0), ([1], 0))
                        _p1 = 190
                        continue
                    if LLX < LENX:
                        XERN1 = _pad(_io.sformat('(I8)', [LLX]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [LENX]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE DIMENSION OF X() = ' + XERN1 + ' MUST BE .GE. THE REQUIRED LENGTH = ' + XERN2], 0), ([14], 0), ([1], 0))
                        _p1 = 190
                        continue
                    if LLRW < 5*NCOLS:
                        XERN1 = _pad(_io.sformat('(I8)', [LLRW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [5*NCOLS]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE DIMENSION OF RW() = ' + XERN1 + ' MUST BE .GE. 5*NCOLS = ' + XERN2], 0), ([15], 0), ([1], 0))
                        _p1 = 190
                        continue
                    if LLIW < 2*NCOLS:
                        XERN1 = _pad(_io.sformat('(I8)', [LLIW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [2*NCOLS]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE DIMENSION OF IW() = ' + XERN1 + ' MUST BE .GE. 2*NCOLS = ' + XERN2], 0), ([16], 0), ([1], 0))
                        _p1 = 190
                        continue
                    if LIOPT < LP + 1:
                        XERN1 = _pad(_io.sformat('(I8)', [LIOPT]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [LP + 1]), 8)
                        xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['THE DIMENSION OF IOPT() = ' + XERN1 + ' MUST BE .GE. THE REQUIRED LEN = ' + XERN2], 0), ([17], 0), ([1], 0))
                        _p1 = 190
                        continue
            _t2 = IGO_[0]
            if _t2 == 1:
                _p1 = 60
                continue
            if _t2 == 2:
                _p1 = 90
                continue
            return
        if _p1 == 60:
            MROWS_[oMROWS] = IOPT_[oIOPT+LOCACC_[0]+1] - 1
            INROWS = IOPT_[oIOPT+LOCACC_[0]+2]
            MNEW = MROWS_[oMROWS] + INROWS
            if MNEW < 0 or MNEW > MDW:
                XERN1 = _pad(_io.sformat('(I8)', [MNEW]), 8)
                XERN2 = _pad(_io.sformat('(I8)', [MDW]), 8)
                xermsg((['SLATEC'], 0), (['DBOLS'], 0), (['NO. OF ROWS = ' + XERN1 + ' MUST BE .GE. 0 .AND. .LE. MDW = ' + XERN2], 0), ([10], 0), ([1], 0))
                _p1 = 190
                continue
            for J in range(1, min(NCOLS + 1, MNEW) + 1):
                for I in range(MNEW, max(MROWS_[oMROWS], J), -1):
                    IBIG = idamax(([I - J], 0), (W_, oW+J+J*s1W), ([1], 0)) + J - 1
                    drotg((W_, oW+IBIG+J*s1W), (W_, oW+I+J*s1W), (SC_, 0), (SS_, 0))
                    drot(([NCOLS + 1 - J], 0), (W_, oW+IBIG+(J + 1)*s1W), _MDW, (W_, oW+I+(J + 1)*s1W), _MDW, (SC_, 0), (SS_, 0))
                    W_[oW+I+J*s1W] = ZERO
            MROWS_[oMROWS] = min(NCOLS + 1, MNEW)
            IOPT_[oIOPT+LOCACC_[0]+1] = MROWS_[oMROWS] + 1
            IGO_[0] = IOPT_[oIOPT+LOCACC_[0]]
            if IGO_[0] == 2:
                IGO_[0] = 0
            return
        if _p1 == 90:
            for J in range(1, NCOLS + 1):
                _p3 = 0
                while True:
                    if _p3 == 0:
                        _t4 = ISCALE_[0]
                        if _t4 == 1:
                            _p3 = 100
                            continue
                        if _t4 == 2:
                            _p3 = 110
                            continue
                        if _t4 == 3:
                            _p3 = 120
                            continue
                        if _t4 == 4:
                            _p3 = 130
                            continue
                        _j = 140
                        break
                    if _p3 == 100:
                        IBIG = idamax(_MROWS, (W_, oW+J*s1W+1), ([1], 0))
                        RW_[oRW+J] = abs(W_[oW+IBIG+J*s1W])
                        if RW_[oRW+J] == ZERO:
                            RW_[oRW+J] = ONE
                        else:
                            RW_[oRW+J] = ONE/RW_[oRW+J]
                        _j = 140
                        break
                    if _p3 == 110:
                        RW_[oRW+J] = dnrm2(_MROWS, (W_, oW+J*s1W+1), ([1], 0))
                        if RW_[oRW+J] == ZERO:
                            RW_[oRW+J] = ONE
                        else:
                            RW_[oRW+J] = ONE/RW_[oRW+J]
                        _j = 140
                        break
                    if _p3 == 120:
                        RW_[oRW+1] = ONE
                        dcopy(_NCOLS, _RW, ([0], 0), _RW, ([1], 0))
                        _p1 = 160
                        _j = 160
                        break
                    if _p3 == 130:
                        _p1 = 160
                        _j = 160
                        break
                    break
                if _j in (140,):
                    _j = 0; continue
                if _j: break
            if _j:
                _j = 0; continue
            _p1 = 160
        if _p1 == 160:
            for J in range(1, NCOLS + 1):
                IW_[oIW+J] = J
                IW_[oIW+J + NCOLS] = 1
                RW_[oRW+3*NCOLS + J] = BL_[oBL+J]
                RW_[oRW+4*NCOLS + J] = BU_[oBU+J]
            dbolsm(_W, _MDW, _MROWS, _NCOLS, (RW_, oRW+3*NCOLS+1), (RW_, oRW+4*NCOLS+1), _IND, (IOPT_, oIOPT+LOPT_[0]), _X, _RNORM, _MODE, (RW_, oRW+NCOLS+1), (RW_, oRW+2*NCOLS+1), _RW, _IW, (IW_, oIW+NCOLS+1))
            IGO_[0] = 0
            return
        if _p1 == 190:
            if MODE_[oMODE] >= 0:
                MODE_[oMODE] = -NERR
            IGO_[0] = 0
            return
        break
