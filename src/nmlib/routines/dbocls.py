from .._rt import _io, _pad
from .d1mach import d1mach
from .dasum import dasum
from .dbols import dbols
from .dcopy import dcopy
from .ddot import ddot
from .dnrm2 import dnrm2
from .dscal import dscal
from .xermsg import xermsg

CHECKL_ = [False]
ACCUM_ = [False]
IGO_ = [0]

def dbocls(_W, _MDW, _MCON, _MROWS, _NCOLS, _BL, _BU, _IND, _IOPT, _X, _RNORMC, _RNORM, _MODE, _RW, _IW):
    """Solve the bounded and constrained least squares problem consisting of solving the equation E*X = F  (in the least squares sense) subject to the linear constraints C*X = Y."""
    MDW = _MDW[0][_MDW[1]]
    MCON_, oMCON = _MCON
    MROWS_, oMROWS = _MROWS
    NCOLS = _NCOLS[0][_NCOLS[1]]
    RNORMC_, oRNORMC = _RNORMC
    RNORM_, oRNORM = _RNORM
    MODE_, oMODE = _MODE
    MOUT_ = [0]
    MODEC_ = [0]
    M_ = [0]
    ANORM = CNORM = ONE = DRELPR = T = T1 = T2 = WT = ZERO = 0.0
    FILTER = PRETRI = False
    XERN1 = XERN2 = '        '
    XERN3 = XERN4 = '                '
    NERR = J = LENX = ISCALE = LOPT = MOPT = LP = LDS = IP = JP = LBOU = LBOUM = 0
    LOCACC = LOCDIM = LMDW = LNDW = LLB = LLX = LLRW = LLIW = LIOPT = MDWL = INROWS = MNEW = 0
    IRW = IIW = I = ICASE = LRW = LIW = 0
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
    JOPT = [0]*5
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            NERR = 0
            MODE_[oMODE] = 0
            if IGO_[0] == 0:
                if MDW <= 0:
                    XERN1 = _pad(_io.sformat('(I8)', [MDW]), 8)
                    xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['MDW = ' + XERN1 + ' MUST BE POSITIVE.'], 0), ([53], 0), ([1], 0))
                    _p1 = 260
                    continue
                if MCON_[oMCON] < 0:
                    XERN1 = _pad(_io.sformat('(I8)', [MCON_[oMCON]]), 8)
                    xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['MCON = ' + XERN1 + ' MUST BE NON-NEGATIVE'], 0), ([54], 0), ([1], 0))
                    _p1 = 260
                    continue
                if NCOLS <= 0:
                    XERN1 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                    xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['NCOLS = ' + XERN1 + ' THE NO. OF VARIABLES, MUST BE POSITIVE.'], 0), ([55], 0), ([1], 0))
                    _p1 = 260
                    continue
                for J in range(1, NCOLS + MCON_[oMCON] + 1):
                    if IND_[oIND+J] < 1 or IND_[oIND+J] > 4:
                        XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [IND_[oIND+J]]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['IND(' + XERN1 + ') = ' + XERN2 + ' MUST BE 1-4.'], 0), ([56], 0), ([1], 0))
                        _p1 = 260
                        _j = 260
                        break
                if _j:
                    _j = 0; continue
                for J in range(1, NCOLS + MCON_[oMCON] + 1):
                    if IND_[oIND+J] == 3:
                        if BL_[oBL+J] > BU_[oBU+J]:
                            XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                            XERN3 = _pad(_io.sformat('(1PE15.6)', [BL_[oBL+J]]), 16)
                            XERN4 = _pad(_io.sformat('(1PE15.6)', [BU_[oBU+J]]), 16)
                            xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['BOUND BL(' + XERN1 + ') = ' + XERN3 + ' IS .GT. BU(' + XERN1 + ') = ' + XERN4], 0), ([57], 0), ([1], 0))
                            _p1 = 260
                            _j = 260
                            break
                if _j:
                    _j = 0; continue
                ZERO = 0.0
                ONE = 1.0
                DRELPR = d1mach(([4], 0))
                CHECKL_[0] = False
                FILTER = True
                LENX = 2*(NCOLS + MCON_[oMCON]) + 2
                ISCALE = 1
                IGO_[0] = 1
                ACCUM_[0] = False
                PRETRI = True
                LOPT = 0
                MOPT = 0
                LP = 0
                LDS = 0
                while True:
                    LP = LP + LDS
                    IP = IOPT_[oIOPT+LP+1]
                    JP = abs(IP)
                    if IP == 99:
                        if LOPT == 0:
                            LOPT = -(LP + 2)
                        if MOPT == 0:
                            MOPT = -(abs(LOPT) + 7)
                        if LOPT < 0:
                            LBOU = abs(LOPT)
                        else:
                            LBOU = LOPT - 15
                        IOPT_[oIOPT+LBOU] = 4
                        IOPT_[oIOPT+LBOU+1] = 1
                        IOPT_[oIOPT+LBOU+2] = 5
                        IOPT_[oIOPT+LBOU+3] = 8
                        IOPT_[oIOPT+LBOU+4] = 6
                        IOPT_[oIOPT+LBOU+6] = 99
                        if LOPT > 0:
                            IOPT_[oIOPT+LBOU+5] = LOPT - LBOU + 1
                        else:
                            IOPT_[oIOPT+LBOU+4] = -IOPT_[oIOPT+LBOU+4]
                        if MOPT < 0:
                            LBOUM = abs(MOPT)
                        else:
                            LBOUM = MOPT - 8
                        IOPT_[oIOPT+LBOUM] = 5
                        IOPT_[oIOPT+LBOUM+1] = NCOLS + MCON_[oMCON] + 1
                        IOPT_[oIOPT+LBOUM+2] = 6
                        IOPT_[oIOPT+LBOUM+3] = NCOLS + MCON_[oMCON] + 2
                        IOPT_[oIOPT+LBOUM+4] = MCON_[oMCON]
                        IOPT_[oIOPT+LBOUM+5] = 1
                        IOPT_[oIOPT+LBOUM+7] = 99
                        if MOPT > 0:
                            IOPT_[oIOPT+LBOUM+6] = MOPT - LBOUM + 1
                        else:
                            IOPT_[oIOPT+LBOUM+5] = -IOPT_[oIOPT+LBOUM+5]
                    elif JP == 99:
                        LDS = 1
                    elif JP == 1:
                        if IP > 0:
                            LOCACC = LP + 2
                            IOPT_[oIOPT+LOCACC+1] = MCON_[oMCON] + 1
                            ACCUM_[0] = True
                            IOPT_[oIOPT+LOCACC] = IGO_[0]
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
                            CHECKL_[0] = True
                        LDS = 8
                        continue
                    elif JP == 3:
                        if IP > 0:
                            ISCALE = IOPT_[oIOPT+LP+2]
                            if ISCALE < 1 or ISCALE > 3:
                                XERN1 = _pad(_io.sformat('(I8)', [ISCALE]), 8)
                                xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['ISCALE OPTION = ' + XERN1 + ' MUST BE 1-3'], 0), ([48], 0), ([1], 0))
                                _p1 = 260
                                _j = 260
                                break
                        LDS = 2
                        continue
                    elif JP == 4:
                        if IP > 0:
                            ISCALE = 4
                            if IOPT_[oIOPT+LP+2] <= 0:
                                XERN1 = _pad(_io.sformat('(I8)', [IOPT_[oIOPT+LP+2]]), 8)
                                xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['OFFSET PAST X(NCOLS) (' + XERN1 + ') FOR USER-PROVIDED COLUMN SCALING MUST BE POSITIVE.'], 0), ([49], 0), ([1], 0))
                                _p1 = 260
                                _j = 260
                                break
                            dcopy(_NCOLS, (X_, oX+NCOLS + IOPT_[oIOPT+LP+2]), ([1], 0), _RW, ([1], 0))
                            LENX = LENX + NCOLS
                            for J in range(1, NCOLS + 1):
                                if RW_[oRW+J] <= ZERO:
                                    XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                                    XERN3 = _pad(_io.sformat('(1PE15.6)', [RW_[oRW+J]]), 16)
                                    xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['EACH PROVIDED COLUMN SCALE FACTOR MUST BE ' + 'POSITIVE.$$COMPONENT ' + XERN1 + ' NOW = ' + XERN3], 0), ([50], 0), ([1], 0))
                                    _p1 = 260
                                    _j = 260
                                    break
                            if _j: break
                        LDS = 2
                        continue
                    elif JP == 5:
                        if IP > 0:
                            LOPT = IOPT_[oIOPT+LP+2]
                        LDS = 2
                        continue
                    elif JP == 6:
                        if IP > 0:
                            MOPT = IOPT_[oIOPT+LP+2]
                        LDS = 2
                        continue
                    elif JP == 7:
                        if IP > 0:
                            LP = IOPT_[oIOPT+LP+2] - 1
                            LDS = 0
                        else:
                            LDS = 2
                        continue
                    elif JP == 8:
                        FILTER = not IP > 0
                        LDS = 1
                        continue
                    elif JP == 9:
                        PRETRI = not IP > 0
                        LDS = 1
                        continue
                    else:
                        XERN1 = _pad(_io.sformat('(I8)', [JP]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['OPTION NUMBER = ' + XERN1 + ' IS NOT DEFINED.'], 0), ([51], 0), ([1], 0))
                        _p1 = 260
                        _j = 260
                        break
                    break
                if _j:
                    _j = 0; continue
                if CHECKL_[0]:
                    if FILTER and not ACCUM_[0]:
                        MDWL = MCON_[oMCON] + max(MROWS_[oMROWS], NCOLS)
                    else:
                        MDWL = MCON_[oMCON] + NCOLS + 1
                    if LMDW < MDWL:
                        XERN1 = _pad(_io.sformat('(I8)', [LMDW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [MDWL]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE ROW DIMENSION OF W(,) = ' + XERN1 + ' MUST BE .GE. THE NUMBER OF EFFECTIVE ROWS = ' + XERN2], 0), ([41], 0), ([1], 0))
                        _p1 = 260
                        continue
                    if LNDW < NCOLS + MCON_[oMCON] + 1:
                        XERN1 = _pad(_io.sformat('(I8)', [LNDW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [NCOLS + MCON_[oMCON] + 1]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE COLUMN DIMENSION OF W(,) = ' + XERN1 + ' MUST BE .GE. NCOLS+MCON+1 = ' + XERN2], 0), ([42], 0), ([1], 0))
                        _p1 = 260
                        continue
                    if LLB < NCOLS + MCON_[oMCON]:
                        XERN1 = _pad(_io.sformat('(I8)', [LLB]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [NCOLS + MCON_[oMCON]]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE DIMENSIONS OF THE ARRAYS BS(), BU(), AND IND() = ' + XERN1 + ' MUST BE .GE. NCOLS+MCON = ' + XERN2], 0), ([43], 0), ([1], 0))
                        _p1 = 260
                        continue
                    if LLX < LENX:
                        XERN1 = _pad(_io.sformat('(I8)', [LLX]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [LENX]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE DIMENSION OF X() = ' + XERN1 + ' MUST BE .GE. THE REQUIRED LENGTH = ' + XERN2], 0), ([44], 0), ([1], 0))
                        _p1 = 260
                        continue
                    if LLRW < 6*NCOLS + 5*MCON_[oMCON]:
                        XERN1 = _pad(_io.sformat('(I8)', [LLRW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [6*NCOLS + 5*MCON_[oMCON]]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE DIMENSION OF RW() = ' + XERN1 + ' MUST BE .GE. 6*NCOLS+5*MCON = ' + XERN2], 0), ([45], 0), ([1], 0))
                        _p1 = 260
                        continue
                    if LLIW < 2*NCOLS + 2*MCON_[oMCON]:
                        XERN1 = _pad(_io.sformat('(I8)', [LLIW]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [2*NCOLS + 2*MCON_[oMCON]]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE DIMENSION OF IW() = ' + XERN1 + ' MUST BE .GE. 2*NCOLS+2*MCON = ' + XERN2], 0), ([46], 0), ([1], 0))
                        _p1 = 260
                        continue
                    if LIOPT < LP + 17:
                        XERN1 = _pad(_io.sformat('(I8)', [LIOPT]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [LP + 17]), 8)
                        xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['THE DIMENSION OF IOPT() = ' + XERN1 + ' MUST BE .GE. THE REQUIRED LEN = ' + XERN2], 0), ([47], 0), ([1], 0))
                        _p1 = 260
                        continue
            if ACCUM_[0]:
                MROWS_[oMROWS] = IOPT_[oIOPT+LOCACC+1] - 1 - MCON_[oMCON]
                INROWS = IOPT_[oIOPT+LOCACC+2]
                MNEW = MROWS_[oMROWS] + INROWS
                if MNEW < 0 or MNEW + MCON_[oMCON] > MDW:
                    XERN1 = _pad(_io.sformat('(I8)', [MNEW]), 8)
                    XERN2 = _pad(_io.sformat('(I8)', [MDW - MCON_[oMCON]]), 8)
                    xermsg((['SLATEC'], 0), (['DBOCLS'], 0), (['NO. OF ROWS = ' + XERN1 + ' MUST BE .GE. 0 .AND. .LE. MDW-MCON = ' + XERN2], 0), ([52], 0), ([1], 0))
                    _p1 = 260
                    continue
            JOPT[0] = 1
            JOPT[1] = 2
            JOPT[3] = MROWS_[oMROWS]
            JOPT[4] = 99
            IRW = NCOLS + 1
            IIW = 1
            if ACCUM_[0] or PRETRI:
                dbols((W_, oW+MCON_[oMCON]+s1W+1), _MDW, (MOUT_, 0), _NCOLS, _BL, _BU, _IND, (JOPT, 0), _X, _RNORM, _MODE, (RW_, oRW+IRW), (IW_, oIW+IIW))
            else:
                MOUT_[0] = MROWS_[oMROWS]
            if ACCUM_[0]:
                ACCUM_[0] = IOPT_[oIOPT+LOCACC] == 1
                IOPT_[oIOPT+LOCACC+1] = JOPT[2] + MCON_[oMCON]
                MROWS_[oMROWS] = min(NCOLS + 1, MNEW)
            if ACCUM_[0]:
                return
            dcopy((MOUT_, 0), (W_, oW+MCON_[oMCON]+(NCOLS + 1)*s1W+1), ([1], 0), (W_, oW+MCON_[oMCON]+(NCOLS + MCON_[oMCON] + 1)*s1W+1), ([1], 0))
            if MCON_[oMCON] > 0 and FILTER:
                for I in range(1, MCON_[oMCON] + 1):
                    dcopy(_NCOLS, (W_, oW+I+s1W), _MDW, (W_, oW+MCON_[oMCON]+(NCOLS + I)*s1W+1), ([1], 0))
                for J in range(NCOLS + 1, NCOLS + MCON_[oMCON] + 1 + 1):
                    W_[oW+J*s1W+1] = ZERO
                    dcopy(_MCON, (W_, oW+J*s1W+1), ([0], 0), (W_, oW+J*s1W+1), ([1], 0))
                W_[oW+(NCOLS + 1)*s1W+1] = -ONE
                dcopy(_MCON, (W_, oW+(NCOLS + 1)*s1W+1), ([0], 0), (W_, oW+(NCOLS + 1)*s1W+1), ([MDW + 1], 0))
                JOPT[0] = 99
                IRW = NCOLS + 1
                IIW = 1
                dbols(_W, _MDW, _MCON, ([NCOLS + MCON_[oMCON]], 0), _BL, _BU, _IND, (JOPT, 0), _X, _RNORMC, (MODEC_, 0), (RW_, oRW+IRW), (IW_, oIW+IIW))
                for J in range(NCOLS + 1, NCOLS + MCON_[oMCON] + 1):
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            ICASE = IND_[oIND+J]
                            if ICASE < 4:
                                T = ddot(_NCOLS, (W_, oW+MCON_[oMCON]+J*s1W+1), ([1], 0), _X, ([1], 0))
                            _t3 = ICASE
                            if _t3 == 1:
                                _p2 = 80
                                continue
                            if _t3 == 2:
                                _p2 = 90
                                continue
                            if _t3 == 3:
                                _p2 = 100
                                continue
                            if _t3 == 4:
                                _p2 = 110
                                continue
                            _j = 120
                            break
                        if _p2 == 80:
                            BL_[oBL+J] = min(T, BL_[oBL+J])
                            _j = 120
                            break
                        if _p2 == 90:
                            BU_[oBU+J] = max(T, BU_[oBU+J])
                            _j = 120
                            break
                        if _p2 == 100:
                            BL_[oBL+J] = min(T, BL_[oBL+J])
                            BU_[oBU+J] = max(T, BU_[oBU+J])
                            _j = 120
                            break
                        if _p2 == 110:
                            pass
                        break
                    if _j:
                        _j = 0; continue
                for J in range(NCOLS + 1, NCOLS + MCON_[oMCON] + 1):
                    dcopy(_NCOLS, (W_, oW+MCON_[oMCON]+J*s1W+1), ([1], 0), (W_, oW+J - NCOLS+s1W), _MDW)
            if MCON_[oMCON] > 0:
                for J in range(NCOLS + 1, NCOLS + MCON_[oMCON] + 1):
                    W_[oW+MCON_[oMCON]+J*s1W+1] = ZERO
                    dcopy((MOUT_, 0), (W_, oW+MCON_[oMCON]+J*s1W+1), ([0], 0), (W_, oW+MCON_[oMCON]+J*s1W+1), ([1], 0))
                for J in range(NCOLS + 1, NCOLS + MCON_[oMCON] + 1 + 1):
                    W_[oW+J*s1W+1] = ZERO
                    dcopy(_MCON, (W_, oW+J*s1W+1), ([0], 0), (W_, oW+J*s1W+1), ([1], 0))
                W_[oW+(NCOLS + 1)*s1W+1] = -ONE
                dcopy(_MCON, (W_, oW+(NCOLS + 1)*s1W+1), ([0], 0), (W_, oW+(NCOLS + 1)*s1W+1), ([MDW + 1], 0))
            CNORM = ZERO
            ANORM = ZERO
            for J in range(1, NCOLS + 1):
                T1 = dasum(_MCON, (W_, oW+J*s1W+1), ([1], 0))
                T2 = dasum((MOUT_, 0), (W_, oW+MCON_[oMCON]+s1W+1), ([1], 0))
                T = T1 + T2
                if T == ZERO:
                    T = ONE
                CNORM = max(CNORM, T1)
                ANORM = max(ANORM, T2)
                X_[oX+NCOLS + MCON_[oMCON] + J] = ONE/T
            _t4 = ISCALE
            if _t4 == 1:
                _p1 = 180
                continue
            if _t4 == 2:
                _p1 = 190
                continue
            if _t4 == 3:
                _p1 = 210
                continue
            if _t4 == 4:
                _p1 = 220
                continue
            _p1 = 230
            continue
        if _p1 == 180:
            _p1 = 230
            continue
        if _p1 == 190:
            for J in range(1, NCOLS + 1):
                T = dnrm2(([MCON_[oMCON] + MOUT_[0]], 0), (W_, oW+J*s1W+1), ([1], 0))
                if T == ZERO:
                    T = ONE
                X_[oX+NCOLS + MCON_[oMCON] + J] = ONE/T
            _p1 = 230
            continue
        if _p1 == 210:
            X_[oX+NCOLS + MCON_[oMCON]+1] = ONE
            dcopy(_NCOLS, (X_, oX+NCOLS + MCON_[oMCON]+1), ([0], 0), (X_, oX+NCOLS + MCON_[oMCON]+1), ([1], 0))
            _p1 = 230
            continue
        if _p1 == 220:
            dcopy(_NCOLS, _RW, ([1], 0), (X_, oX+NCOLS + MCON_[oMCON]+1), ([1], 0))
            _p1 = 230
        if _p1 == 230:
            for J in range(NCOLS + 1, NCOLS + MCON_[oMCON] + 1):
                X_[oX+NCOLS + MCON_[oMCON] + J] = ONE
            WT = DRELPR
            if ANORM > ZERO:
                WT = WT/ANORM
            if CNORM > ZERO:
                WT = WT*CNORM
            for I in range(1, MOUT_[0] + 1):
                dscal(_NCOLS, ([WT], 0), (W_, oW+I + MCON_[oMCON]+s1W), _MDW)
            dscal((MOUT_, 0), ([WT], 0), (W_, oW+MCON_[oMCON]+(MCON_[oMCON] + NCOLS + 1)*s1W+1), ([1], 0))
            LRW = 1
            LIW = 1
            X_[oX+2*(NCOLS + MCON_[oMCON])+1] = ZERO
            X_[oX+2*(NCOLS + MCON_[oMCON])+2] = ONE/WT
            M_[0] = MOUT_[0] + MCON_[oMCON]
            dbols(_W, _MDW, (M_, 0), ([NCOLS + MCON_[oMCON]], 0), _BL, _BU, _IND, (IOPT_, oIOPT+LBOU), _X, _RNORM, _MODE, (RW_, oRW+LRW), (IW_, oIW+LIW))
            RNORM_[oRNORM] = RNORM_[oRNORM]/WT
            _p1 = 260
        if _p1 == 260:
            if MODE_[oMODE] >= 0:
                MODE_[oMODE] = -NERR
            IGO_[0] = 0
            return
        break
