from .._rt import _io, _pad
from .dplpmn import dplpmn
from .xermsg import xermsg

def dsplp(_DUSRMT, _MRELAS, _NVARS, _COSTS, _PRGOPT, _DATTRV, _BL, _BU, _IND, _INFO, _PRIMAL, _DUALS, _IBASIS, _WORK, _LW, _IWORK, _LIW):
    """Solve linear programming problems involving at most a few thousand constraints and variables. Takes advantage of sparsity in the constraint matrix."""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    INFO_, oINFO = _INFO
    LW = _LW[0][_LW[1]]
    LIW = _LIW[0][_LIW[1]]
    ZERO = 0.0
    XERN1 = XERN2 = '        '
    IOPT = LMX = LBM = LAST = IADBIG = ICTMAX = ICTOPT = NEXT = NERR = LAMAT = LCSC = LCOLNR = 0
    LERD = LERP = LBASMA = LWR = LRZ = LRG = LRPRIM = LRHS = LWW = LWORK = LIMAT = LIBB = 0
    LIBRC = LIPR = LIWR = LIWORK = KEY = 0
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
    IBASIS_, oIBASIS_ = _IBASIS
    oIBASIS = oIBASIS_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    ZERO = 0.0
    IOPT = 1
    if MRELAS <= 0:
        XERN1 = _pad(_io.sformat('(I8)', [MRELAS]), 8)
        xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['VALUE OF MRELAS MUST BE ' + '.GT. 0.  NOW = ' + XERN1], 0), ([5], 0), ([1], 0))
        INFO_[oINFO] = -5
        return
    if NVARS <= 0:
        XERN1 = _pad(_io.sformat('(I8)', [NVARS]), 8)
        xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['VALUE OF NVARS MUST BE ' + '.GT. 0.  NOW = ' + XERN1], 0), ([6], 0), ([1], 0))
        INFO_[oINFO] = -6
        return
    LMX = 4*NVARS + 7
    LBM = 8*MRELAS
    LAST = 1
    IADBIG = 10000
    ICTMAX = 1000
    ICTOPT = 0
    while True:
        NEXT = int(PRGOPT_[oPRGOPT+LAST])
        if NEXT <= 0 or NEXT > IADBIG:
            NERR = 14
            xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['THE USER OPTION ARRAY HAS UNDEFINED DATA.'], 0), ([NERR], 0), ([IOPT], 0))
            INFO_[oINFO] = -NERR
            return
        if NEXT == 1:
            if LMX < NVARS + 7:
                XERN1 = _pad(_io.sformat('(I8)', [LMX]), 8)
                xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['USER-DEFINED VALUE OF ' + 'LAMAT = ' + XERN1 + ' MUST BE .GE. NVARS+7.'], 0), ([20], 0), ([1], 0))
                INFO_[oINFO] = -20
                return
            if not LBM < 0:
                LAMAT = 1
                LCSC = LAMAT + LMX
                LCOLNR = LCSC + NVARS
                LERD = LCOLNR + NVARS
                LERP = LERD + MRELAS
                LBASMA = LERP + MRELAS
                LWR = LBASMA + LBM
                LRZ = LWR + MRELAS
                LRG = LRZ + NVARS + MRELAS
                LRPRIM = LRG + NVARS + MRELAS
                LRHS = LRPRIM + MRELAS
                LWW = LRHS + MRELAS
                LWORK = LWW + MRELAS - 1
                LIMAT = 1
                LIBB = LIMAT + LMX
                LIBRC = LIBB + NVARS + MRELAS
                LIPR = LIBRC + 2*LBM
                LIWR = LIPR + 2*MRELAS
                LIWORK = LIWR + 8*MRELAS - 1
                if LW < LWORK or LIW < LIWORK:
                    XERN1 = _pad(_io.sformat('(I8)', [LWORK]), 8)
                    XERN2 = _pad(_io.sformat('(I8)', [LIWORK]), 8)
                    xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['WORK OR IWORK IS NOT LONG ' + 'ENOUGH. LW MUST BE = ' + XERN1 + ' AND LIW MUST BE = ' + XERN2], 0), ([4], 0), ([1], 0))
                    INFO_[oINFO] = -4
                    return
                dplpmn(_DUSRMT, _MRELAS, _NVARS, _COSTS, _PRGOPT, _DATTRV, _BL, _BU, _IND, _INFO, _PRIMAL, _DUALS, (WORK_, oWORK+LAMAT), (WORK_, oWORK+LCSC), (WORK_, oWORK+LCOLNR), (WORK_, oWORK+LERD), (WORK_, oWORK+LERP), (WORK_, oWORK+LBASMA), (WORK_, oWORK+LWR), (WORK_, oWORK+LRZ), (WORK_, oWORK+LRG), (WORK_, oWORK+LRPRIM), (WORK_, oWORK+LRHS), (WORK_, oWORK+LWW), ([LMX], 0), ([LBM], 0), _IBASIS, (IWORK_, oIWORK+LIBB), (IWORK_, oIWORK+LIMAT), (IWORK_, oIWORK+LIBRC), (IWORK_, oIWORK+LIPR), (IWORK_, oIWORK+LIWR))
                return
            NERR = 21
            xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['USER-DEFINED VALUE OF LBM MUST BE .GE. 0.'], 0), ([NERR], 0), ([IOPT], 0))
            INFO_[oINFO] = -NERR
            return
        if ICTOPT > ICTMAX:
            NERR = 15
            xermsg((['SLATEC'], 0), (['DSPLP'], 0), (['OPTION ARRAY PROCESSING IS CYCLING.'], 0), ([NERR], 0), ([IOPT], 0))
            INFO_[oINFO] = -NERR
            return
        KEY = int(PRGOPT_[oPRGOPT+LAST+1])
        if KEY == 53:
            if PRGOPT_[oPRGOPT+LAST+2] != ZERO:
                LMX = int(PRGOPT_[oPRGOPT+LAST+3])
                LBM = int(PRGOPT_[oPRGOPT+LAST+4])
        ICTOPT = ICTOPT + 1
        LAST = NEXT
        continue
