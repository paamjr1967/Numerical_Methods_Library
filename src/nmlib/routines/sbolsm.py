from .._rt import _imod, _io, _pad, sqrt
from .ivout import ivout
from .r1mach import r1mach
from .saxpy import saxpy
from .scopy import scopy
from .sdot import sdot
from .smout import smout
from .snrm2 import snrm2
from .srot import srot
from .srotg import srotg
from .sswap import sswap
from .svout import svout
from .xermsg import xermsg

def sbolsm(_W, _MDW, _MINPUT, _NCOLS, _BL, _BU, _IND, _IOPT, _X, _RNORM, _MODE, _RW, _WW, _SCL, _IBASIS, _IBB):
    """Subsidiary to SBOCLS and SBOLS"""
    MDW = _MDW[0][_MDW[1]]
    MINPUT = _MINPUT[0][_MINPUT[1]]
    NCOLS = _NCOLS[0][_NCOLS[1]]
    RNORM_, oRNORM = _RNORM
    MODE_, oMODE = _MODE
    CL1_ = [0.0]
    CL2_ = [0.0]
    CL3_ = [0.0]
    SC_ = [0.0]
    SS_ = [0.0]
    ALPHA = BETA = BOU = COLABV = COLBLO = BIG = FAC = T = TOLIND = WT = T1 = T2 = 0.0
    WBIG = WLARGE = WMAG = XNEW = TOLSZE = 0.0
    FOUND = CONSTR = False
    XERN1 = XERN2 = '        '
    XERN3 = XERN4 = '                '
    J = ITMAX = MVAL = IPRINT = LP = LDS = IP = JP = IOFF = I = MROWS = NSETB = 0
    ITER = IGOPR = JCOL = ITEMP = JLARGE = JMAG = JBIG = LGOPR = JDROP1 = JDROP2 = JDROP = IDUM = 0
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
    WW_, oWW_ = _WW
    oWW = oWW_ - 1
    SCL_, oSCL_ = _SCL
    oSCL = oSCL_ - 1
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    IBB_, oIBB_ = _IBB
    oIBB = oIBB_ - 1
    def INEXT(IDUM_f): return min(IDUM_f + 1, MROWS)
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if MINPUT <= 0:
                XERN1 = _pad(_io.sformat('(I8)', [MINPUT]), 8)
                xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE NUMBER OF ROWS = ' + XERN1 + ' MUST BE POSITIVE.'], 0), ([31], 0), ([1], 0))
                MODE_[oMODE] = -31
                return
            if NCOLS <= 0:
                XERN1 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE NUMBER OF COLUMNS = ' + XERN1 + ' MUST BE POSITIVE.'], 0), ([32], 0), ([1], 0))
                MODE_[oMODE] = -32
                return
            if MDW < MINPUT:
                XERN1 = _pad(_io.sformat('(I8)', [MDW]), 8)
                XERN2 = _pad(_io.sformat('(I8)', [MINPUT]), 8)
                xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE ROW DIMENSION OF W(,) = ' + XERN1 + ' MUST BE .GE. THE NUMBER OF ROWS = ' + XERN2], 0), ([33], 0), ([1], 0))
                MODE_[oMODE] = -33
                return
            for J in range(1, NCOLS + 1):
                if IND_[oIND+J] < 1 or IND_[oIND+J] > 4:
                    XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                    XERN2 = _pad(_io.sformat('(I8)', [IND_[oIND+J]]), 8)
                    xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['FOR J = ' + XERN1 + ' THE CONSTRAINT INDICATOR MUST BE 1-4'], 0), ([34], 0), ([1], 0))
                    MODE_[oMODE] = -34
                    return
            for J in range(1, NCOLS + 1):
                if IND_[oIND+J] == 3:
                    if BU_[oBU+J] < BL_[oBL+J]:
                        XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [BL_[oBL+J]]), 16)
                        XERN4 = _pad(_io.sformat('(1PE15.6)', [BU_[oBU+J]]), 16)
                        xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['FOR J = ' + XERN1 + ' THE LOWER BOUND = ' + XERN3 + ' IS .GT. THE UPPER BOUND = ' + XERN4], 0), ([35], 0), ([1], 0))
                        MODE_[oMODE] = -35
                        return
            for J in range(1, NCOLS + 1):
                if IBASIS_[oIBASIS+J] < 1 or IBASIS_[oIBASIS+J] > NCOLS:
                    XERN1 = _pad(_io.sformat('(I8)', [IBASIS_[oIBASIS+J]]), 8)
                    XERN2 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                    xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE INPUT ORDER OF COLUMNS = ' + XERN1 + ' IS NOT BETWEEN 1 AND NCOLS = ' + XERN2], 0), ([36], 0), ([1], 0))
                    MODE_[oMODE] = -36
                    return
                if IBB_[oIBB+J] <= 0:
                    XERN1 = _pad(_io.sformat('(I8)', [J]), 8)
                    XERN2 = _pad(_io.sformat('(I8)', [IBB_[oIBB+J]]), 8)
                    xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE BOUND POLARITY FLAG IN COMPONENT J = ' + XERN1 + ' MUST BE POSITIVE.$$NOW = ' + XERN2], 0), ([37], 0), ([1], 0))
                    MODE_[oMODE] = -37
                    return
            FAC = 0.75
            TOLIND = sqrt(r1mach(([4], 0)))
            TOLSZE = sqrt(r1mach(([4], 0)))
            ITMAX = 5*max(MINPUT, NCOLS)
            WT = 1.0
            MVAL = 0
            IPRINT = 0
            LP = 0
            LDS = 0
            while True:
                LP = LP + LDS
                IP = IOPT_[oIOPT+LP+1]
                JP = abs(IP)
                if IP == 99:
                    _p1 = 470
                    _j = 470
                    break
                elif JP == 99:
                    LDS = 1
                elif JP == 1:
                    if IP > 0:
                        LP = IOPT_[oIOPT+LP+2] - 1
                        LDS = 0
                    else:
                        LDS = 2
                elif JP == 2:
                    if IP > 0:
                        IOFF = IOPT_[oIOPT+LP+2]
                        if IOFF <= 0:
                            XERN1 = _pad(_io.sformat('(I8)', [IOFF]), 8)
                            XERN2 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE OFFSET = ' + XERN1 + ' BEYOND POSITION NCOLS = ' + XERN2 + ' MUST BE POSITIVE FOR OPTION NUMBER 2.'], 0), ([24], 0), ([1], 0))
                            MODE_[oMODE] = -24
                            return
                        TOLIND = X_[oX+NCOLS + IOFF]
                        if TOLIND < r1mach(([4], 0)):
                            XERN3 = _pad(_io.sformat('(1PE15.6)', [TOLIND]), 16)
                            XERN4 = _pad(_io.sformat('(1PE15.6)', [r1mach(([4], 0))]), 16)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE TOLERANCE FOR RANK DETERMINATION = ' + XERN3 + ' IS LESS THAN MACHINE PRECISION = ' + XERN4], 0), ([25], 0), ([0], 0))
                            MODE_[oMODE] = -25
                    LDS = 2
                elif JP == 3:
                    if IP > 0:
                        IOFF = IOPT_[oIOPT+LP+2]
                        if IOFF <= 0:
                            XERN1 = _pad(_io.sformat('(I8)', [IOFF]), 8)
                            XERN2 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE OFFSET = ' + XERN1 + ' BEYOND POSITION NCOLS = ' + XERN2 + ' MUST BE POSITIVE FOR OPTION NUMBER 3.'], 0), ([26], 0), ([1], 0))
                            MODE_[oMODE] = -26
                            return
                        TOLSZE = X_[oX+NCOLS + IOFF]
                        if TOLSZE <= 0.0:
                            XERN3 = _pad(_io.sformat('(1PE15.6)', [TOLSZE]), 16)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE RECIPROCAL ' + 'OF THE BLOW-UP FACTOR FOR REJECTING VARIABLES ' + 'MUST BE POSITIVE.$$NOW = ' + XERN3], 0), ([27], 0), ([1], 0))
                            MODE_[oMODE] = -27
                            return
                    LDS = 2
                elif JP == 4:
                    if IP > 0:
                        ITMAX = IOPT_[oIOPT+LP+2]
                        if ITMAX <= 0:
                            XERN1 = _pad(_io.sformat('(I8)', [ITMAX]), 8)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE MAXIMUM NUMBER OF ITERATIONS = ' + XERN1 + ' MUST BE POSITIVE.'], 0), ([28], 0), ([1], 0))
                            MODE_[oMODE] = -28
                            return
                    LDS = 2
                elif JP == 5:
                    if IP > 0:
                        IOFF = IOPT_[oIOPT+LP+2]
                        if IOFF <= 0:
                            XERN1 = _pad(_io.sformat('(I8)', [IOFF]), 8)
                            XERN2 = _pad(_io.sformat('(I8)', [NCOLS]), 8)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE OFFSET = ' + XERN1 + ' BEYOND POSITION NCOLS = ' + XERN2 + ' MUST BE POSITIVE FOR OPTION NUMBER 5.'], 0), ([29], 0), ([1], 0))
                            MODE_[oMODE] = -29
                            return
                        FAC = X_[oX+NCOLS + IOFF]
                        if FAC < 0.0:
                            XERN3 = _pad(_io.sformat('(1PE15.6)', [FAC]), 16)
                            xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE FACTOR (NCOLS/MINPUT) WHERE PRE-' + 'TRIANGULARIZING IS PERFORMED MUST BE NON-' + 'NEGATIVE.$$NOW = ' + XERN3], 0), ([30], 0), ([0], 0))
                            MODE_[oMODE] = -30
                            return
                    LDS = 2
                elif JP == 6:
                    if IP > 0:
                        IOFF = IOPT_[oIOPT+LP+2]
                        MVAL = IOPT_[oIOPT+LP+3]
                        WT = X_[oX+NCOLS + IOFF]
                    if MVAL < 0 or MVAL > MINPUT or WT <= 0.0:
                        XERN1 = _pad(_io.sformat('(I8)', [MVAL]), 8)
                        XERN2 = _pad(_io.sformat('(I8)', [MINPUT]), 8)
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [WT]), 16)
                        xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE ROW SEPARATOR TO APPLY WEIGHTING (' + XERN1 + ') MUST LIE BETWEEN 0 AND MINPUT = ' + XERN2 + '.$$WEIGHT = ' + XERN3 + ' MUST BE POSITIVE.'], 0), ([38], 0), ([0], 0))
                        MODE_[oMODE] = -38
                        return
                    LDS = 3
                elif JP == 7:
                    if IP > 0:
                        IPRINT = 1
                    LDS = 2
                else:
                    XERN1 = _pad(_io.sformat('(I8)', [IP]), 8)
                    xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['THE OPTION NUMBER = ' + XERN1 + ' IS NOT DEFINED.'], 0), ([23], 0), ([1], 0))
                    MODE_[oMODE] = -23
                    return
                continue
            if _j:
                _j = 0; continue
            _p1 = 470
        if _p1 == 470:
            if FAC*MINPUT > NCOLS:
                for J in range(1, NCOLS + 1 + 1):
                    _r2 = range(MINPUT, J + MVAL, -1)
                    for I in _r2:
                        srotg((W_, oW+I+J*s1W-1), (W_, oW+I+J*s1W), (SC_, 0), (SS_, 0))
                        W_[oW+I+J*s1W] = 0.0
                        srot(([NCOLS - J + 1], 0), (W_, oW+I+(J + 1)*s1W-1), _MDW, (W_, oW+I+(J + 1)*s1W), _MDW, (SC_, 0), (SS_, 0))
                    else: I = _r2.start + len(_r2)*_r2.step
                MROWS = NCOLS + MVAL + 1
            else:
                MROWS = MINPUT
            scopy(_NCOLS, ([0.0], 0), ([0], 0), _X, ([1], 0))
            BIG = r1mach(([2], 0))
            for J in range(1, NCOLS + 1):
                if IND_[oIND+J] == 1:
                    BU_[oBU+J] = BIG
                elif IND_[oIND+J] == 2:
                    BL_[oBL+J] = -BIG
                elif IND_[oIND+J] == 4:
                    BL_[oBL+J] = -BIG
                    BU_[oBU+J] = BIG
            for J in range(1, NCOLS + 1):
                if BL_[oBL+J] <= 0.0 and 0.0 <= BU_[oBU+J] and abs(BU_[oBU+J]) < abs(BL_[oBL+J]) or BU_[oBU+J] < 0.0:
                    T = BU_[oBU+J]
                    BU_[oBU+J] = -BL_[oBL+J]
                    BL_[oBL+J] = -T
                    SCL_[oSCL+J] = -SCL_[oSCL+J]
                    _r3 = range(1, MROWS + 1)
                    for I in _r3:
                        W_[oW+I+J*s1W] = -W_[oW+I+J*s1W]
                    else: I = _r3.start + len(_r3)*_r3.step
                if BL_[oBL+J] >= 0.0:
                    IBASIS_[oIBASIS+J] = -IBASIS_[oIBASIS+J]
                    T = -BL_[oBL+J]
                    BU_[oBU+J] = BU_[oBU+J] + T
                    saxpy(([MROWS], 0), ([T], 0), (W_, oW+J*s1W+1), ([1], 0), (W_, oW+(NCOLS + 1)*s1W+1), ([1], 0))
            NSETB = 0
            ITER = 0
            if IPRINT > 0:
                smout(([MROWS], 0), ([NCOLS + 1], 0), _MDW, _W, (["(' PRETRI. INPUT MATRIX')"], 0), ([-4], 0))
                svout(_NCOLS, _BL, (["(' LOWER BOUNDS')"], 0), ([-4], 0))
                svout(_NCOLS, _BU, (["(' UPPER BOUNDS')"], 0), ([-4], 0))
            while True:
                ITER = ITER + 1
                if ITER > ITMAX:
                    XERN1 = _pad(_io.sformat('(I8)', [ITMAX]), 8)
                    xermsg((['SLATEC'], 0), (['SBOLSM'], 0), (['MORE THAN ITMAX = ' + XERN1 + ' ITERATIONS SOLVING BOUNDED LEAST SQUARES PROBLEM.'], 0), ([22], 0), ([1], 0))
                    MODE_[oMODE] = -22
                    IGOPR = 1
                else:
                    _p4 = 0
                    while True:
                        if _p4 == 0:
                            scopy(_NCOLS, ([0.0], 0), ([0], 0), _WW, ([1], 0))
                            for J in range(NSETB + 1, NCOLS + 1):
                                JCOL = abs(IBASIS_[oIBASIS+J])
                                WW_[oWW+J] = sdot(([MROWS - NSETB], 0), (W_, oW+INEXT(NSETB)+J*s1W), ([1], 0), (W_, oW+INEXT(NSETB)+(NCOLS + 1)*s1W), ([1], 0))*abs(SCL_[oSCL+JCOL])
                            if IPRINT > 0:
                                svout(_NCOLS, _WW, (["(' GRADIENT VALUES')"], 0), ([-4], 0))
                                ivout(_NCOLS, _IBASIS, (["(' INTERNAL VARIABLE ORDER')"], 0), ([-4], 0))
                                ivout(_NCOLS, _IBB, (["(' BOUND POLARITY')"], 0), ([-4], 0))
                            while True:
                                _p5 = 0
                                while True:
                                    if _p5 == 0:
                                        if NSETB == MROWS:
                                            FOUND = False
                                            _p4 = 120
                                            _j = 120
                                            break
                                        WLARGE = -BIG
                                        WMAG = -BIG
                                        for J in range(NSETB + 1, NCOLS + 1):
                                            T = WW_[oWW+J]
                                            if T != BIG:
                                                ITEMP = IBASIS_[oIBASIS+J]
                                                JCOL = abs(ITEMP)
                                                T1 = snrm2(([MVAL - NSETB], 0), (W_, oW+INEXT(NSETB)+J*s1W), ([1], 0))
                                                if ITEMP < 0:
                                                    if _imod(IBB_[oIBB+JCOL], 2) == 0:
                                                        T = -T
                                                    if T < 0.0:
                                                        continue
                                                    if MVAL > NSETB:
                                                        T = T1
                                                    if T > WLARGE:
                                                        WLARGE = T
                                                        JLARGE = J
                                                else:
                                                    if MVAL > NSETB:
                                                        T = T1
                                                    if abs(T) > WMAG:
                                                        WMAG = abs(T)
                                                        JMAG = J
                                        JBIG = 0
                                        WBIG = 0.0
                                        if WLARGE > 0.0:
                                            JBIG = JLARGE
                                            WBIG = WLARGE
                                        if WMAG >= WBIG:
                                            JBIG = JMAG
                                            WBIG = WMAG
                                        if JBIG == 0:
                                            FOUND = False
                                            if IPRINT > 0:
                                                ivout(([0], 0), ([I], 0), (["(' FOUND NO VARIABLE TO ENTER')"], 0), ([-4], 0))
                                            _p4 = 120
                                            _j = 120
                                            break
                                        if IPRINT > 0:
                                            ivout(([1], 0), ([JBIG], 0), (["(' TRY TO BRING IN THIS COL.')"], 0), ([-4], 0))
                                        if MVAL <= NSETB:
                                            CL1_[0] = snrm2(([MVAL], 0), (W_, oW+JBIG*s1W+1), ([1], 0))
                                            CL2_[0] = abs(WT)*snrm2(([NSETB - MVAL], 0), (W_, oW+INEXT(MVAL)+JBIG*s1W), ([1], 0))
                                            CL3_[0] = abs(WT)*snrm2(([MROWS - NSETB], 0), (W_, oW+INEXT(NSETB)+JBIG*s1W), ([1], 0))
                                            srotg((CL1_, 0), (CL2_, 0), (SC_, 0), (SS_, 0))
                                            COLABV = abs(CL1_[0])
                                            COLBLO = CL3_[0]
                                        else:
                                            CL1_[0] = snrm2(([NSETB], 0), (W_, oW+JBIG*s1W+1), ([1], 0))
                                            CL2_[0] = snrm2(([MVAL - NSETB], 0), (W_, oW+INEXT(NSETB)+JBIG*s1W), ([1], 0))
                                            CL3_[0] = abs(WT)*snrm2(([MROWS - MVAL], 0), (W_, oW+INEXT(MVAL)+JBIG*s1W), ([1], 0))
                                            COLABV = CL1_[0]
                                            srotg((CL2_, 0), (CL3_, 0), (SC_, 0), (SS_, 0))
                                            COLBLO = abs(CL2_[0])
                                        if COLBLO <= TOLIND*COLABV:
                                            WW_[oWW+JBIG] = BIG
                                            if IPRINT > 0:
                                                ivout(([0], 0), ([I], 0), (["(' VARIABLE IS DEPENDENT, NOT USED.')"], 0), ([-4], 0))
                                            _j = 210
                                            break
                                        NSETB = NSETB + 1
                                        if NSETB != JBIG:
                                            sswap(([MROWS], 0), (W_, oW+NSETB*s1W+1), ([1], 0), (W_, oW+JBIG*s1W+1), ([1], 0))
                                            sswap(([1], 0), (WW_, oWW+NSETB), ([1], 0), (WW_, oWW+JBIG), ([1], 0))
                                            ITEMP = IBASIS_[oIBASIS+NSETB]
                                            IBASIS_[oIBASIS+NSETB] = IBASIS_[oIBASIS+JBIG]
                                            IBASIS_[oIBASIS+JBIG] = ITEMP
                                        if MROWS > NSETB:
                                            _r6 = range(MROWS, NSETB, -1)
                                            for I in _r6:
                                                if I != MVAL + 1:
                                                    srotg((W_, oW+I+NSETB*s1W-1), (W_, oW+I+NSETB*s1W), (SC_, 0), (SS_, 0))
                                                    W_[oW+I+NSETB*s1W] = 0.0
                                                    srot(([NCOLS - NSETB + 1], 0), (W_, oW+I+(NSETB + 1)*s1W-1), _MDW, (W_, oW+I+(NSETB + 1)*s1W), _MDW, (SC_, 0), (SS_, 0))
                                            else: I = _r6.start + len(_r6)*_r6.step
                                            if MVAL >= NSETB and MVAL < MROWS:
                                                srotg((W_, oW+NSETB+NSETB*s1W), (W_, oW+MVAL+NSETB*s1W+1), (SC_, 0), (SS_, 0))
                                                W_[oW+MVAL+NSETB*s1W+1] = 0.0
                                                srot(([NCOLS - NSETB + 1], 0), (W_, oW+NSETB+(NSETB + 1)*s1W), _MDW, (W_, oW+MVAL+(NSETB + 1)*s1W+1), _MDW, (SC_, 0), (SS_, 0))
                                        if W_[oW+NSETB+NSETB*s1W] == 0.0:
                                            WW_[oWW+NSETB] = BIG
                                            NSETB = NSETB - 1
                                            if IPRINT > 0:
                                                ivout(([0], 0), ([I], 0), (["(' PIVOT IS ZERO, NOT USED.')"], 0), ([-4], 0))
                                            _j = 210
                                            break
                                        ITEMP = IBASIS_[oIBASIS+NSETB]
                                        JCOL = abs(ITEMP)
                                        XNEW = W_[oW+NSETB+(NCOLS + 1)*s1W]/W_[oW+NSETB+NSETB*s1W]/abs(SCL_[oSCL+JCOL])
                                        if ITEMP < 0:
                                            if WW_[oWW+NSETB] >= 0.0 and XNEW <= 0.0 or WW_[oWW+NSETB] <= 0.0 and XNEW >= 0.0:
                                                _p5 = 240
                                                continue
                                        FOUND = True
                                        _p4 = 120
                                        _j = 120
                                        break
                                    if _p5 == 240:
                                        WW_[oWW+NSETB] = BIG
                                        NSETB = NSETB - 1
                                        if IPRINT > 0:
                                            ivout(([0], 0), ([I], 0), (["(' VARIABLE HAS BAD DIRECTION, NOT USED.')"], 0), ([-4], 0))
                                        _j = 210
                                        break
                                    break
                                if _j in (210,):
                                    _j = 0; continue
                                if _j: break
                                break
                            if _j:
                                _j = 0; continue
                            _p4 = 270
                        if _p4 == 270:
                            scopy(([NSETB], 0), (W_, oW+(NCOLS + 1)*s1W+1), ([1], 0), _RW, ([1], 0))
                            for J in range(NSETB, 0, -1):
                                RW_[oRW+J] = RW_[oRW+J]/W_[oW+J+J*s1W]
                                JCOL = abs(IBASIS_[oIBASIS+J])
                                T = RW_[oRW+J]
                                if _imod(IBB_[oIBB+JCOL], 2) == 0:
                                    RW_[oRW+J] = -RW_[oRW+J]
                                saxpy(([J - 1], 0), ([-T], 0), (W_, oW+J*s1W+1), ([1], 0), _RW, ([1], 0))
                                RW_[oRW+J] = RW_[oRW+J]/abs(SCL_[oSCL+JCOL])
                            if IPRINT > 0:
                                svout(([NSETB], 0), _RW, (["(' SOLN. VALUES')"], 0), ([-4], 0))
                                ivout(([NSETB], 0), _IBASIS, (["(' COLS. USED')"], 0), ([-4], 0))
                            if LGOPR == 2:
                                scopy(([NSETB], 0), _RW, ([1], 0), _X, ([1], 0))
                                for J in range(1, NSETB + 1):
                                    ITEMP = IBASIS_[oIBASIS+J]
                                    JCOL = abs(ITEMP)
                                    if ITEMP < 0:
                                        BOU = 0.0
                                    else:
                                        BOU = BL_[oBL+JCOL]
                                    if -BOU != BIG:
                                        BOU = BOU/abs(SCL_[oSCL+JCOL])
                                    if X_[oX+J] <= BOU:
                                        JDROP1 = J
                                        _p4 = 340
                                        _j = 340
                                        break
                                    BOU = BU_[oBU+JCOL]
                                    if BOU != BIG:
                                        BOU = BOU/abs(SCL_[oSCL+JCOL])
                                    if X_[oX+J] >= BOU:
                                        JDROP2 = J
                                        _p4 = 340
                                        _j = 340
                                        break
                                if _j:
                                    _j = 0; continue
                            else:
                                ALPHA = 2.0
                                BETA = 2.0
                                X_[oX+NSETB] = 0.0
                                for J in range(1, NSETB + 1):
                                    ITEMP = IBASIS_[oIBASIS+J]
                                    JCOL = abs(ITEMP)
                                    T1 = 2.0
                                    T2 = 2.0
                                    if ITEMP < 0:
                                        BOU = 0.0
                                    else:
                                        BOU = BL_[oBL+JCOL]
                                    if -BOU != BIG:
                                        BOU = BOU/abs(SCL_[oSCL+JCOL])
                                    if RW_[oRW+J] <= BOU:
                                        T1 = (X_[oX+J] - BOU)/(X_[oX+J] - RW_[oRW+J])
                                    BOU = BU_[oBU+JCOL]
                                    if BOU != BIG:
                                        BOU = BOU/abs(SCL_[oSCL+JCOL])
                                    if RW_[oRW+J] >= BOU:
                                        T2 = (BOU - X_[oX+J])/(RW_[oRW+J] - X_[oX+J])
                                    if T1 < ALPHA:
                                        ALPHA = T1
                                        JDROP1 = J
                                    if T2 < BETA:
                                        BETA = T2
                                        JDROP2 = J
                                CONSTR = ALPHA < 2.0 or BETA < 2.0
                                if not CONSTR:
                                    scopy(([NSETB], 0), _RW, ([1], 0), _X, ([1], 0))
                                    _j = 580
                                    break
                                for J in range(1, NSETB + 1):
                                    X_[oX+J] = X_[oX+J] + min(ALPHA, BETA)*(RW_[oRW+J] - X_[oX+J])
                                if ALPHA <= BETA:
                                    JDROP2 = 0
                                else:
                                    JDROP1 = 0
                            _p4 = 340
                        if _p4 == 340:
                            if JDROP1 + JDROP2 <= 0 or NSETB <= 0:
                                _j = 580
                                break
                            JDROP = JDROP1 + JDROP2
                            ITEMP = IBASIS_[oIBASIS+JDROP]
                            JCOL = abs(ITEMP)
                            if JDROP2 > 0:
                                T = BU_[oBU+JCOL]
                                if ITEMP > 0:
                                    BU_[oBU+JCOL] = T - BL_[oBL+JCOL]
                                    BL_[oBL+JCOL] = -T
                                    ITEMP = -ITEMP
                                    SCL_[oSCL+JCOL] = -SCL_[oSCL+JCOL]
                                    _r7 = range(1, JDROP + 1)
                                    for I in _r7:
                                        W_[oW+I+JDROP*s1W] = -W_[oW+I+JDROP*s1W]
                                    else: I = _r7.start + len(_r7)*_r7.step
                                else:
                                    IBB_[oIBB+JCOL] = IBB_[oIBB+JCOL] + 1
                                    if _imod(IBB_[oIBB+JCOL], 2) == 0:
                                        T = -T
                            else:
                                if ITEMP < 0.0:
                                    T = 0.0
                                else:
                                    T = -BL_[oBL+JCOL]
                                    BU_[oBU+JCOL] = BU_[oBU+JCOL] + T
                                    ITEMP = -ITEMP
                            saxpy(([JDROP], 0), ([T], 0), (W_, oW+JDROP*s1W+1), ([1], 0), (W_, oW+(NCOLS + 1)*s1W+1), ([1], 0))
                            scopy(([JDROP], 0), (W_, oW+JDROP*s1W+1), ([1], 0), _RW, ([1], 0))
                            for J in range(JDROP + 1, NSETB + 1):
                                IBASIS_[oIBASIS+J-1] = IBASIS_[oIBASIS+J]
                                X_[oX+J-1] = X_[oX+J]
                                scopy(([J], 0), (W_, oW+J*s1W+1), ([1], 0), (W_, oW+(J - 1)*s1W+1), ([1], 0))
                            IBASIS_[oIBASIS+NSETB] = ITEMP
                            W_[oW+NSETB*s1W+1] = 0.0
                            scopy(([MROWS - JDROP], 0), (W_, oW+NSETB*s1W+1), ([0], 0), (W_, oW+JDROP+NSETB*s1W+1), ([1], 0))
                            scopy(([JDROP], 0), _RW, ([1], 0), (W_, oW+NSETB*s1W+1), ([1], 0))
                            NSETB = NSETB - 1
                            _r8 = range(JDROP, NSETB + 1)
                            for I in _r8:
                                if I == MVAL:
                                    T = 0.0
                                    for J in range(I, NSETB + 1):
                                        JCOL = abs(IBASIS_[oIBASIS+J])
                                        T1 = abs(W_[oW+I+J*s1W]*SCL_[oSCL+JCOL])
                                        if T1 > T:
                                            JBIG = J
                                            T = T1
                                    _p4 = 400
                                    _j = 400
                                    break
                                srotg((W_, oW+I+I*s1W), (W_, oW+I+I*s1W+1), (SC_, 0), (SS_, 0))
                                W_[oW+I+I*s1W+1] = 0.0
                                srot(([NCOLS - I + 1], 0), (W_, oW+I+(I + 1)*s1W), _MDW, (W_, oW+I+(I + 1)*s1W+1), _MDW, (SC_, 0), (SS_, 0))
                            else: I = _r8.start + len(_r8)*_r8.step
                            if _j:
                                _j = 0; continue
                            _p4 = 430
                            continue
                        if _p4 == 400:
                            sswap(([MROWS], 0), (W_, oW+I*s1W+1), ([1], 0), (W_, oW+JBIG*s1W+1), ([1], 0))
                            sswap(([1], 0), (WW_, oWW+I), ([1], 0), (WW_, oWW+JBIG), ([1], 0))
                            sswap(([1], 0), (X_, oX+I), ([1], 0), (X_, oX+JBIG), ([1], 0))
                            ITEMP = IBASIS_[oIBASIS+I]
                            IBASIS_[oIBASIS+I] = IBASIS_[oIBASIS+JBIG]
                            IBASIS_[oIBASIS+JBIG] = ITEMP
                            JBIG = I
                            for J in range(JBIG, NSETB + 1):
                                _r9 = range(J + 1, MROWS + 1)
                                for I in _r9:
                                    srotg((W_, oW+J+J*s1W), (W_, oW+I+J*s1W), (SC_, 0), (SS_, 0))
                                    W_[oW+I+J*s1W] = 0.0
                                    srot(([NCOLS - J + 1], 0), (W_, oW+J+(J + 1)*s1W), _MDW, (W_, oW+I+(J + 1)*s1W), _MDW, (SC_, 0), (SS_, 0))
                                else: I = _r9.start + len(_r9)*_r9.step
                            _p4 = 430
                        if _p4 == 430:
                            JDROP1 = 0
                            JDROP2 = 0
                            LGOPR = 2
                            _p4 = 270
                            continue
                        if _p4 == 120:
                            if FOUND:
                                LGOPR = 1
                                _p4 = 270
                                continue
                            IGOPR = 2
                        break
                    if _j:
                        _j = 0; continue
                break
            scopy(([NSETB], 0), _X, ([1], 0), _RW, ([1], 0))
            scopy(_NCOLS, ([0.0], 0), ([0], 0), _X, ([1], 0))
            for J in range(1, NSETB + 1):
                JCOL = abs(IBASIS_[oIBASIS+J])
                X_[oX+JCOL] = RW_[oRW+J]*abs(SCL_[oSCL+JCOL])
            for J in range(1, NCOLS + 1):
                if _imod(IBB_[oIBB+J], 2) == 0:
                    X_[oX+J] = BU_[oBU+J] - X_[oX+J]
            for J in range(1, NCOLS + 1):
                JCOL = IBASIS_[oIBASIS+J]
                if JCOL < 0:
                    X_[oX-JCOL] = BL_[oBL-JCOL] + X_[oX-JCOL]
            for J in range(1, NCOLS + 1):
                if SCL_[oSCL+J] < 0.0:
                    X_[oX+J] = -X_[oX+J]
            I = max(NSETB, MVAL)
            RNORM_[oRNORM] = snrm2(([MROWS - I], 0), (W_, oW+INEXT(I)+(NCOLS + 1)*s1W), ([1], 0))
            if IGOPR == 2:
                MODE_[oMODE] = NSETB
            return
        break
