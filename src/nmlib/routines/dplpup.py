from .._rt import _io, _pad
from .dpchng import dpchng
from .dpnnzr import dpnnzr
from .xermsg import xermsg

def dplpup(_DUSRMT, _MRELAS, _NVARS, _PRGOPT, _DATTRV, _BL, _BU, _IND, _INFO, _AMAT, _IMAT, _SIZEUP, _ASMALL, _ABIG):
    """Subsidiary to DSPLP"""
    MRELAS = _MRELAS[0][_MRELAS[1]]
    NVARS = _NVARS[0][_NVARS[1]]
    INFO_, oINFO = _INFO
    SIZEUP = _SIZEUP[0][_SIZEUP[1]]
    ASMALL = _ASMALL[0][_ASMALL[1]]
    ABIG = _ABIG[0][_ABIG[1]]
    AIJ_ = [0.0]
    XVAL_ = [0.0]
    J_ = [0]
    I_ = [0]
    INDCAT_ = [0]
    IPLACE_ = [0]
    INDEX_ = [0]
    AMN = AMX = ZERO = 0.0
    FIRST = False
    XERN1 = XERN2 = '        '
    XERN3 = XERN4 = '                '
    ITMAX = ITCNT = 0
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
    AMAT_, oAMAT_ = _AMAT
    oAMAT = oAMAT_ - 1
    IMAT_, oIMAT_ = _IMAT
    oIMAT = oIMAT_ - 1
    IFLAG = [0]*10
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ZERO = 0.0
            _r2 = range(1, NVARS + 1)
            for J_[0] in _r2:
                if IND_[oIND+J_[0]] < 1 or IND_[oIND+J_[0]] > 4:
                    XERN1 = _pad(_io.sformat('(I8)', [J_[0]]), 8)
                    xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, INDEPENDENT VARIABLE = ' + XERN1 + ' IS NOT DEFINED.'], 0), ([10], 0), ([1], 0))
                    INFO_[oINFO] = -10
                    return
                if IND_[oIND+J_[0]] == 3:
                    if BL_[oBL+J_[0]] > BU_[oBU+J_[0]]:
                        XERN1 = _pad(_io.sformat('(I8)', [J_[0]]), 8)
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [BL_[oBL+J_[0]]]), 16)
                        XERN4 = _pad(_io.sformat('(1PE15.6)', [BU_[oBU+J_[0]]]), 16)
                        xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, LOWER BOUND = ' + XERN3 + ' AND UPPER BOUND = ' + XERN4 + ' FOR INDEPENDENT VARIABLE = ' + XERN1 + ' ARE NOT CONSISTENT.'], 0), ([11], 0), ([1], 0))
                        return
            else: J_[0] = _r2.start + len(_r2)*_r2.step
            _r3 = range(NVARS + 1, NVARS + MRELAS + 1)
            for I_[0] in _r3:
                if IND_[oIND+I_[0]] < 1 or IND_[oIND+I_[0]] > 4:
                    XERN1 = _pad(_io.sformat('(I8)', [I_[0] - NVARS]), 8)
                    xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, DEPENDENT VARIABLE = ' + XERN1 + ' IS NOT DEFINED.'], 0), ([12], 0), ([1], 0))
                    INFO_[oINFO] = -12
                    return
                if IND_[oIND+I_[0]] == 3:
                    if BL_[oBL+I_[0]] > BU_[oBU+I_[0]]:
                        XERN1 = _pad(_io.sformat('(I8)', [I_[0]]), 8)
                        XERN3 = _pad(_io.sformat('(1PE15.6)', [BL_[oBL+I_[0]]]), 16)
                        XERN4 = _pad(_io.sformat('(1PE15.6)', [BU_[oBU+I_[0]]]), 16)
                        xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, LOWER BOUND = ' + XERN3 + ' AND UPPER BOUND = ' + XERN4 + ' FOR DEPENDANT VARIABLE = ' + XERN1 + ' ARE NOT CONSISTENT.'], 0), ([13], 0), ([1], 0))
                        INFO_[oINFO] = -13
                        return
            else: I_[0] = _r3.start + len(_r3)*_r3.step
            IFLAG[0] = 1
            ITMAX = 2*NVARS*MRELAS + 1
            ITCNT = 0
            FIRST = True
            while True:
                ITCNT = ITCNT + 1
                if ITCNT > ITMAX:
                    xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, MORE THAN 2*NVARS*MRELAS ITERATIONS DEFINING ' + 'OR UPDATING MATRIX DATA.'], 0), ([7], 0), ([1], 0))
                    INFO_[oINFO] = -7
                    return
                AIJ_[0] = ZERO
                _DUSRMT((I_, 0), (J_, 0), (AIJ_, 0), (INDCAT_, 0), _PRGOPT, _DATTRV, (IFLAG, 0))
                if IFLAG[0] == 1:
                    IFLAG[0] = 2
                    continue
                if I_[0] < 1 or I_[0] > MRELAS or J_[0] < 1 or J_[0] > NVARS:
                    if IFLAG[0] == 3:
                        if SIZEUP and abs(AIJ_[0]) != ZERO:
                            if FIRST:
                                AMX = abs(AIJ_[0])
                                AMN = abs(AIJ_[0])
                                FIRST = False
                            elif abs(AIJ_[0]) > AMX:
                                AMX = abs(AIJ_[0])
                            elif abs(AIJ_[0]) < AMN:
                                AMN = abs(AIJ_[0])
                        _p1 = 40
                        _j = 40
                        break
                    XERN1 = _pad(_io.sformat('(I8)', [I_[0]]), 8)
                    XERN2 = _pad(_io.sformat('(I8)', [J_[0]]), 8)
                    xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, ROW INDEX = ' + XERN1 + ' OR COLUMN INDEX = ' + XERN2 + ' IS OUT OF RANGE.'], 0), ([8], 0), ([1], 0))
                    INFO_[oINFO] = -8
                    return
                if INDCAT_[0] == 0:
                    dpchng((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, (J_, 0))
                elif INDCAT_[0] == 1:
                    INDEX_[0] = -(I_[0] - 1)
                    dpnnzr((INDEX_, 0), (XVAL_, 0), (IPLACE_, 0), _AMAT, _IMAT, (J_, 0))
                    if INDEX_[0] == I_[0]:
                        AIJ_[0] = AIJ_[0] + XVAL_[0]
                    dpchng((I_, 0), (AIJ_, 0), (IPLACE_, 0), _AMAT, _IMAT, (J_, 0))
                else:
                    XERN1 = _pad(_io.sformat('(I8)', [INDCAT_[0]]), 8)
                    xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (['IN DSPLP, INDICATION FLAG = ' + XERN1 + ' FOR MATRIX DATA MUST BE EITHER 0 OR 1.'], 0), ([9], 0), ([1], 0))
                    INFO_[oINFO] = -9
                    return
                if SIZEUP and abs(AIJ_[0]) != ZERO:
                    if FIRST:
                        AMX = abs(AIJ_[0])
                        AMN = abs(AIJ_[0])
                        FIRST = False
                    elif abs(AIJ_[0]) > AMX:
                        AMX = abs(AIJ_[0])
                    elif abs(AIJ_[0]) < AMN:
                        AMN = abs(AIJ_[0])
                if IFLAG[0] != 3:
                    continue
                break
            if _j:
                _j = 0; continue
            _p1 = 40
        if _p1 == 40:
            if SIZEUP and not FIRST:
                if AMN < ASMALL or AMX > ABIG:
                    xermsg((['SLATEC'], 0), (['DPLPUP'], 0), (["IN DSPLP, A MATRIX ELEMENT'S SIZE IS OUT OF THE " + 'SPECIFIED RANGE.'], 0), ([22], 0), ([1], 0))
                    INFO_[oINFO] = -22
                    return
            return
        break
